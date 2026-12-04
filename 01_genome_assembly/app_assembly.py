"""Genome Assembly module -- standalone Flask app on port 6971.

Linked from the main lab suite dashboard (port 6970) but running as its own
process in its own conda environment, so a heavy assembly job can never take
the rest of the suite down with it.
"""

import json
import os
import shutil
import subprocess
import time

from flask import (Flask, abort, jsonify, redirect, render_template, request,
                   send_file, send_from_directory, url_for)

from pipeline import ncbi, runner
from pipeline import steps as steps_mod
from pipeline.project import (DONE, FAILED, HOSTS_DIR, INCOMING_DIR, LONG_READ_TYPES,
                              PENDING, RUNNING, SHORT_READ_TYPES, Project, _slugify)

app = Flask(__name__)
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
UPLOAD_DIR = os.path.join(BASE_DIR, 'uploads')
os.makedirs(UPLOAD_DIR, exist_ok=True)

# A single chunk of a resumable upload. Large enough that the per-request
# overhead is negligible, small enough that a failed chunk is cheap to retry.
CHUNK_LIMIT = 128 * 1024 * 1024
app.config['MAX_CONTENT_LENGTH'] = CHUNK_LIMIT

# Thresholds that drive the advice shown next to the file picker, so the user
# is told which transfer lane to use *before* a single byte moves.
SIMPLE_UPLOAD_MAX = 2 * 1024 ** 3        # 2 GB
CHUNKED_UPLOAD_MAX = 50 * 1024 ** 3      # 50 GB
SERVER_HOSTNAME = os.environ.get('SERVER_HOSTNAME', 'localhost')

READ_EXTENSIONS = ('.fastq', '.fq', '.fastq.gz', '.fq.gz', '.fasta', '.fa',
                   '.fna', '.fasta.gz', '.fa.gz', '.fna.gz', '.bam')


# ==============================================================================
#  Template helpers
# ==============================================================================

@app.template_filter('humansize')
def humansize(num):
    return ncbi.human_size(num)


@app.template_filter('ago')
def ago(timestamp):
    if not timestamp:
        return '-'
    delta = time.time() - float(timestamp)
    for limit, unit, div in ((60, 'seconds', 1), (3600, 'minutes', 60),
                             (86400, 'hours', 3600), (86400 * 30, 'days', 86400)):
        if delta < limit:
            return '%d %s ago' % (delta / div, unit)
    return time.strftime('%Y-%m-%d', time.localtime(float(timestamp)))


@app.template_filter('duration')
def duration(seconds):
    if not seconds or seconds < 0:
        return '-'
    seconds = int(seconds)
    hours, rem = divmod(seconds, 3600)
    minutes, secs = divmod(rem, 60)
    if hours:
        return '%dh %02dm' % (hours, minutes)
    if minutes:
        return '%dm %02ds' % (minutes, secs)
    return '%ds' % secs


@app.context_processor
def inject_globals():
    return {
        'LONG_READ_TYPES': LONG_READ_TYPES,
        'SHORT_READ_TYPES': SHORT_READ_TYPES,
        'SIMPLE_UPLOAD_MAX': SIMPLE_UPLOAD_MAX,
        'CHUNKED_UPLOAD_MAX': CHUNKED_UPLOAD_MAX,
        'SERVER_HOSTNAME': SERVER_HOSTNAME,
        'INCOMING_DIR': INCOMING_DIR,
        'STATUS': {'PENDING': PENDING, 'RUNNING': RUNNING,
                   'DONE': DONE, 'FAILED': FAILED},
    }


def get_project_or_404(pid):
    proj = Project.load(pid)
    if not proj:
        abort(404)
    return runner.sync_project(proj)


# ==============================================================================
#  Projects
# ==============================================================================

@app.route('/')
def index():
    projects = [runner.sync_project(p) for p in Project.list_all()]
    summaries = []
    for proj in projects:
        applicable = steps_mod.steps_for(proj)
        done = sum(1 for s in applicable if proj.step_status(s.id) == DONE)
        summaries.append({
            'project': proj,
            'route': proj.route(),
            'steps_total': len(applicable),
            'steps_done': done,
            'running': any(proj.step_status(s.id) == RUNNING for s in applicable),
        })
    return render_template('index.html', summaries=summaries)


@app.route('/project/new', methods=['POST'])
def project_new():
    name = (request.form.get('name') or '').strip()
    if not name:
        return redirect(url_for('index', err='A project name is required.'))
    proj = Project.create(name,
                          (request.form.get('description') or '').strip(),
                          (request.form.get('author') or '').strip())
    return redirect(url_for('project_data', pid=proj.id))


@app.route('/project/<pid>')
def project_view(pid):
    proj = get_project_or_404(pid)
    applicable = steps_mod.steps_for(proj)
    rendered = []
    for step in applicable:
        state = proj.step_state(step.id)
        params = dict(steps_mod.defaults_for(step, proj))
        params.update(state.get('params') or {})
        rendered.append({
            'step': step,
            'options': step.options(proj),
            'status': state.get('status', PENDING),
            'params': params,
            'job_id': state.get('job_id'),
            'started': state.get('started'),
            'finished': state.get('finished'),
            'outputs': [{'name': os.path.relpath(p, proj.path), 'path': p}
                        for p in step.outputs(proj)],
        })
    return render_template('project.html', proj=proj, steps=rendered,
                           jobs=runner.jobs_for_project(pid)[:10])


@app.route('/project/<pid>/declare', methods=['POST'])
def project_declare(pid):
    proj = get_project_or_404(pid)
    form = request.form
    proj.data['threads'] = max(1, int(form.get('threads') or 16))
    proj.data['memory_gb'] = max(1, int(form.get('memory_gb') or 500))
    proj.data['genome_size'] = (form.get('genome_size') or '30m').strip()
    if 'author' in form:
        proj.data['author'] = (form.get('author') or '').strip()

    long_type = form.get('long_type') or ''
    if long_type and long_type in LONG_READ_TYPES:
        existing = (proj.data.get('long_reads') or {}).get('files', [])
        proj.data['long_reads'] = {'type': long_type, 'files': existing}
    elif not long_type:
        proj.data['long_reads'] = None

    short_type = form.get('short_type') or ''
    if short_type and short_type in SHORT_READ_TYPES:
        existing = proj.data.get('short_reads') or {}
        proj.data['short_reads'] = {
            'type': short_type,
            'r1': existing.get('r1'),
            'r2': existing.get('r2'),
            'files': existing.get('files', []),
        }
    elif not short_type:
        proj.data['short_reads'] = None

    proj.save()
    return redirect(url_for('project_view', pid=pid))


@app.route('/project/<pid>/delete', methods=['POST'])
def project_delete(pid):
    proj = get_project_or_404(pid)
    proj.delete()
    return redirect(url_for('index'))


@app.route('/project/<pid>/run', methods=['POST'])
def project_run(pid):
    proj = get_project_or_404(pid)
    # A per-step "Run this step" button submits name="step"; the bottom bar
    # submits the "select" checkboxes. Checking the button first means clicking
    # one step never accidentally drags the checked ones along with it.
    selected = request.form.getlist('step') or request.form.getlist('select')

    params_by_step = {}
    for step in steps_mod.steps_for(proj):
        if step.id not in selected:
            continue
        params_by_step[step.id] = collect_params(step, proj, request.form)

    try:
        job_id = runner.launch(proj, selected, params_by_step)
    except runner.LaunchError as exc:
        return render_template('errors.html', proj=proj, errors=exc.args[0]), 400
    return redirect(url_for('job_view', job_id=job_id))


def collect_params(step, proj, form):
    """Read one step's options out of the submitted form."""
    prefix = '%s__' % step.id
    params = {}
    for opt in step.options(proj):
        key = prefix + opt.name
        if opt.type == 'bool':
            params[opt.name] = key in form
        elif opt.type == 'multichoice':
            params[opt.name] = form.getlist(key) or opt.default
        else:
            raw = form.get(key)
            if raw is None or raw == '':
                params[opt.name] = None if opt.default is None else opt.default
                if raw == '' and opt.type in ('int', 'float'):
                    params[opt.name] = None
                continue
            if opt.type == 'int':
                try:
                    params[opt.name] = int(raw)
                except ValueError:
                    params[opt.name] = opt.default
            elif opt.type == 'float':
                try:
                    params[opt.name] = float(raw)
                except ValueError:
                    params[opt.name] = opt.default
            else:
                params[opt.name] = raw
    return params


# ==============================================================================
#  Data intake
# ==============================================================================

@app.route('/project/<pid>/data')
def project_data(pid):
    proj = get_project_or_404(pid)
    return render_template('data.html', proj=proj,
                           library=scan_library(proj),
                           incoming=scan_incoming(),
                           hosts=list_hosts())


def scan_library(proj):
    """Everything registered under the project's reads directory."""
    reads_dir = os.path.join(proj.path, 'reads')
    entries = []
    if not os.path.isdir(reads_dir):
        return entries
    for name in sorted(os.listdir(reads_dir)):
        path = os.path.join(reads_dir, name)
        try:
            real = os.path.realpath(path)
            size = os.path.getsize(real)
        except OSError:
            real, size = path, 0
        entries.append({
            'name': name,
            'path': path,
            'real': real,
            'linked': os.path.islink(path),
            'size': size,
            'assigned': assignment_of(proj, path),
        })
    return entries


def assignment_of(proj, path):
    lr = proj.data.get('long_reads') or {}
    if path in (lr.get('files') or []):
        return 'long'
    sr = proj.data.get('short_reads') or {}
    if path == sr.get('r1'):
        return 'short R1'
    if path == sr.get('r2'):
        return 'short R2'
    if path in (sr.get('files') or []):
        return 'short'
    return ''


def scan_incoming():
    entries = []
    if not os.path.isdir(INCOMING_DIR):
        return entries
    for name in sorted(os.listdir(INCOMING_DIR)):
        path = os.path.join(INCOMING_DIR, name)
        if os.path.isfile(path):
            entries.append({'name': name, 'path': path,
                            'size': os.path.getsize(path),
                            'mtime': os.path.getmtime(path)})
    return entries


@app.route('/project/<pid>/data/register', methods=['POST'])
def data_register(pid):
    """Lane 1: point at a file that already exists on the server.

    Nothing is copied -- a symlink is created instead, so registering half a
    terabyte of reads is instantaneous and costs no disk.
    """
    proj = get_project_or_404(pid)
    raw = request.form.get('paths') or ''
    errors, added = [], 0
    reads_dir = os.path.join(proj.path, 'reads')
    os.makedirs(reads_dir, exist_ok=True)

    for line in raw.splitlines():
        source = line.strip()
        if not source:
            continue
        if not os.path.isabs(source):
            errors.append('%s: give an absolute path.' % source)
            continue
        if os.path.isdir(source):
            matches = [os.path.join(source, f) for f in sorted(os.listdir(source))
                       if f.lower().endswith(READ_EXTENSIONS)]
            if not matches:
                errors.append('%s: no sequence files found in that directory.' % source)
                continue
        elif os.path.isfile(source):
            matches = [source]
        else:
            errors.append('%s: does not exist or is not readable.' % source)
            continue

        for match in matches:
            link = os.path.join(reads_dir, os.path.basename(match))
            if os.path.lexists(link):
                errors.append('%s: already registered.' % os.path.basename(match))
                continue
            os.symlink(match, link)
            added += 1

    return redirect(url_for('project_data', pid=pid,
                            msg='Registered %d file(s).' % added if added else None,
                            err='; '.join(errors) if errors else None))


@app.route('/project/<pid>/data/claim', methods=['POST'])
def data_claim(pid):
    """Lane 4: adopt a file that landed in the rsync/scp drop-box."""
    proj = get_project_or_404(pid)
    names = request.form.getlist('name')
    reads_dir = os.path.join(proj.path, 'reads')
    os.makedirs(reads_dir, exist_ok=True)
    moved = 0
    for name in names:
        source = os.path.join(INCOMING_DIR, os.path.basename(name))
        if not os.path.isfile(source):
            continue
        target = os.path.join(reads_dir, os.path.basename(name))
        if os.path.lexists(target):
            continue
        # Same filesystem, so this is a rename: instant regardless of size.
        shutil.move(source, target)
        moved += 1
    return redirect(url_for('project_data', pid=pid,
                            msg='Claimed %d file(s) from the drop-box.' % moved))


@app.route('/project/<pid>/data/assign', methods=['POST'])
def data_assign(pid):
    """Tell the project which registered files are which library."""
    proj = get_project_or_404(pid)
    form = request.form

    long_files = form.getlist('long_files')
    if long_files:
        long_type = form.get('long_type') or proj.long_type or 'ont_raw'
        proj.data['long_reads'] = {'type': long_type, 'files': long_files}
    elif form.get('clear_long'):
        proj.data['long_reads'] = None

    r1 = form.get('short_r1') or None
    r2 = form.get('short_r2') or None
    if r1:
        short_type = form.get('short_type') or proj.short_type or 'illumina_pe'
        proj.data['short_reads'] = {'type': short_type, 'r1': r1, 'r2': r2,
                                    'files': [f for f in (r1, r2) if f]}
    elif form.get('clear_short'):
        proj.data['short_reads'] = None

    proj.save()
    return redirect(url_for('project_data', pid=pid, msg='Library assignment saved.'))


@app.route('/project/<pid>/data/unregister', methods=['POST'])
def data_unregister(pid):
    proj = get_project_or_404(pid)
    name = os.path.basename(request.form.get('name') or '')
    path = os.path.join(proj.path, 'reads', name)
    if os.path.islink(path):
        os.unlink(path)          # only the link goes; the source file is untouched
    elif os.path.isfile(path):
        os.remove(path)
    for key in ('long_reads', 'short_reads'):
        block = proj.data.get(key)
        if not block:
            continue
        block['files'] = [f for f in block.get('files', []) if f != path]
        if block.get('r1') == path:
            block['r1'] = None
        if block.get('r2') == path:
            block['r2'] = None
    proj.save()
    return redirect(url_for('project_data', pid=pid))


# --- Lane 2: fetch from a URL or from the public archives ---------------------

@app.route('/api/search/runs')
def api_search_runs():
    try:
        rows = ncbi.search_runs(request.args.get('q', ''),
                                limit=int(request.args.get('limit', 50)))
    except ncbi.ArchiveError as exc:
        return jsonify({'error': str(exc)}), 502
    for row in rows:
        row['total_human'] = ncbi.human_size(row['total_bytes'])
    return jsonify({'runs': rows})


@app.route('/api/search/genomes')
def api_search_genomes():
    try:
        rows = ncbi.search_genomes(
            request.args.get('q', ''),
            limit=int(request.args.get('limit', 40)),
            reference_only=request.args.get('reference') == '1')
    except ncbi.ArchiveError as exc:
        return jsonify({'error': str(exc)}), 502
    for row in rows:
        row['size_human'] = ncbi.human_size(row['total_length'])
    return jsonify({'genomes': rows})


@app.route('/project/<pid>/data/fetch_runs', methods=['POST'])
def data_fetch_runs(pid):
    proj = get_project_or_404(pid)
    accessions = [a for a in (request.form.get('accessions') or '').split(',') if a]
    method = request.form.get('method') or 'aria2'
    if not accessions:
        return redirect(url_for('project_data', pid=pid,
                                err='Select at least one run to download.'))
    try:
        runs = ncbi.search_runs(','.join(accessions), limit=len(accessions) * 4)
    except ncbi.ArchiveError as exc:
        return redirect(url_for('project_data', pid=pid, err=str(exc)))

    reads_dir = os.path.join(proj.path, 'reads')
    commands = []
    for run in runs:
        commands += ncbi.download_run_commands(
            run, reads_dir, method=method, threads=proj.threads)
    job_id = runner.launch_commands(
        'Download %s' % ', '.join(accessions), commands,
        cwd=proj.path, project_id=pid, kind='download_reads')
    return redirect(url_for('job_view', job_id=job_id))


@app.route('/project/<pid>/data/fetch_url', methods=['POST'])
def data_fetch_url(pid):
    proj = get_project_or_404(pid)
    urls = [u.strip() for u in (request.form.get('urls') or '').splitlines() if u.strip()]
    if not urls:
        return redirect(url_for('project_data', pid=pid, err='No URL given.'))
    reads_dir = os.path.join(proj.path, 'reads')
    commands = []
    for url in urls:
        commands += ncbi.download_url_commands(url, reads_dir)
    job_id = runner.launch_commands('Download %d URL(s)' % len(urls), commands,
                                    cwd=proj.path, project_id=pid,
                                    kind='download_url')
    return redirect(url_for('job_view', job_id=job_id))


# --- Lane 3: resumable chunked upload ----------------------------------------
# The browser slices the file and sends raw chunk bodies in parallel. Each chunk
# seeks to its own offset in a pre-allocated file, so there is no reassembly
# pass at the end -- which matters when the file is 30 GB.

@app.route('/project/<pid>/upload/init', methods=['POST'])
def upload_init(pid):
    proj = get_project_or_404(pid)
    payload = request.get_json(force=True, silent=True) or {}
    filename = os.path.basename(payload.get('filename') or '')
    size = int(payload.get('size') or 0)
    chunk_size = int(payload.get('chunk_size') or 0)
    if not filename or size <= 0 or chunk_size <= 0:
        return jsonify({'error': 'filename, size and chunk_size are required.'}), 400
    if chunk_size > CHUNK_LIMIT:
        return jsonify({'error': 'Chunk size above the %s server limit.'
                                 % ncbi.human_size(CHUNK_LIMIT)}), 400

    reads_dir = os.path.join(proj.path, 'reads')
    os.makedirs(reads_dir, exist_ok=True)
    target = os.path.join(reads_dir, filename)

    upload_id = '%s__%s' % (pid, _slugify(filename))
    state_dir = os.path.join(UPLOAD_DIR, upload_id)
    os.makedirs(state_dir, exist_ok=True)
    state_path = os.path.join(state_dir, 'state.json')

    # An interrupted upload of the same file resumes instead of restarting.
    # Which chunks already landed is derived from the marker files rather than
    # from a counter, so a crash mid-upload cannot leave the two disagreeing.
    if os.path.exists(state_path) and os.path.exists(target):
        with open(state_path) as fh:
            state = json.load(fh)
        if state.get('size') == size and state.get('chunk_size') == chunk_size:
            received = sorted(int(n.split('_')[1])
                              for n in os.listdir(state_dir) if n.startswith('chunk_'))
            return jsonify({'upload_id': upload_id, 'received': received,
                            'resumed': True})

    if os.path.lexists(target):
        return jsonify({'error': 'A file named %s is already registered.' % filename}), 409

    with open(target, 'wb') as fh:
        fh.truncate(size)        # pre-allocate so chunks can seek and write
    state = {'filename': filename, 'target': target, 'size': size,
             'chunk_size': chunk_size, 'started': time.time()}
    with open(state_path, 'w') as fh:
        json.dump(state, fh)
    return jsonify({'upload_id': upload_id, 'received': [], 'resumed': False})


@app.route('/project/<pid>/upload/chunk', methods=['PUT'])
def upload_chunk(pid):
    get_project_or_404(pid)
    upload_id = request.args.get('upload_id') or ''
    try:
        index = int(request.args.get('index'))
    except (TypeError, ValueError):
        return jsonify({'error': 'Missing chunk index.'}), 400

    state_dir = os.path.join(UPLOAD_DIR, os.path.basename(upload_id))
    state_path = os.path.join(state_dir, 'state.json')
    if not os.path.exists(state_path):
        return jsonify({'error': 'Unknown upload; start again.'}), 404
    with open(state_path) as fh:
        state = json.load(fh)

    body = request.get_data()
    if not body:
        return jsonify({'error': 'Empty chunk.'}), 400

    offset = index * state['chunk_size']
    with open(state['target'], 'r+b') as fh:
        fh.seek(offset)
        fh.write(body)

    # One marker file per chunk: concurrent writers never race on shared state.
    open(os.path.join(state_dir, 'chunk_%08d' % index), 'w').close()
    return jsonify({'ok': True, 'index': index, 'bytes': len(body)})


@app.route('/project/<pid>/upload/finish', methods=['POST'])
def upload_finish(pid):
    proj = get_project_or_404(pid)
    payload = request.get_json(force=True, silent=True) or {}
    upload_id = os.path.basename(payload.get('upload_id') or '')
    state_dir = os.path.join(UPLOAD_DIR, upload_id)
    state_path = os.path.join(state_dir, 'state.json')
    if not os.path.exists(state_path):
        return jsonify({'error': 'Unknown upload.'}), 404
    with open(state_path) as fh:
        state = json.load(fh)

    expected = -(-state['size'] // state['chunk_size'])
    received = len([n for n in os.listdir(state_dir) if n.startswith('chunk_')])
    if received < expected:
        return jsonify({'error': 'Only %d of %d chunks arrived.' % (received, expected),
                        'missing': True}), 409

    actual = os.path.getsize(state['target'])
    if actual != state['size']:
        return jsonify({'error': 'Size mismatch: expected %d bytes, got %d.'
                                 % (state['size'], actual)}), 500

    shutil.rmtree(state_dir, ignore_errors=True)
    return jsonify({'ok': True, 'path': state['target'],
                    'name': os.path.basename(state['target'])})


# ==============================================================================
#  Shared host-genome library
# ==============================================================================

def list_hosts():
    hosts = []
    if not os.path.isdir(HOSTS_DIR):
        return hosts
    for slug in sorted(os.listdir(HOSTS_DIR)):
        manifest = os.path.join(HOSTS_DIR, slug, 'host.json')
        if not os.path.exists(manifest):
            continue
        with open(manifest) as fh:
            host = json.load(fh)
        host['bowtie2_ready'] = steps_mod.host_bowtie2_ready(host)
        host['minimap2_ready'] = steps_mod.host_minimap2_ready(host)
        host['fasta_ready'] = bool(host.get('fasta') and os.path.exists(host['fasta']))
        try:
            host['size'] = os.path.getsize(host['fasta'])
        except (OSError, TypeError):
            host['size'] = 0
        hosts.append(host)
    return hosts


@app.route('/hosts')
def hosts_view():
    return render_template('hosts.html', hosts=list_hosts())


@app.route('/hosts/add_ncbi', methods=['POST'])
def hosts_add_ncbi():
    accession = (request.form.get('accession') or '').strip()
    label = (request.form.get('label') or accession).strip()
    if not accession:
        return redirect(url_for('hosts_view', err='An accession is required.'))
    slug = _slugify(label or accession)
    host_dir = os.path.join(HOSTS_DIR, slug)
    os.makedirs(host_dir, exist_ok=True)
    host = {'slug': slug, 'label': label, 'accession': accession,
            'fasta': os.path.join(host_dir, 'genome.fna.gz'),
            'source': 'ncbi', 'added': time.time()}
    with open(os.path.join(host_dir, 'host.json'), 'w') as fh:
        json.dump(host, fh, indent=2)
    commands = ncbi.download_genome_commands(accession, host_dir, slug)
    job_id = runner.launch_commands('Fetch host genome %s' % label, commands,
                                    cwd=host_dir, kind='download_genome')
    return redirect(url_for('job_view', job_id=job_id))


@app.route('/hosts/add_path', methods=['POST'])
def hosts_add_path():
    """Register a host genome that is already on the server, or was uploaded."""
    label = (request.form.get('label') or '').strip()
    source = (request.form.get('path') or '').strip()
    if not label or not source:
        return redirect(url_for('hosts_view', err='Label and path are both required.'))
    if not os.path.isfile(source):
        return redirect(url_for('hosts_view', err='%s does not exist.' % source))
    slug = _slugify(label)
    host_dir = os.path.join(HOSTS_DIR, slug)
    os.makedirs(host_dir, exist_ok=True)
    target = os.path.join(host_dir, 'genome' + ('.fna.gz' if source.endswith('.gz')
                                                else '.fna'))
    if not os.path.lexists(target):
        os.symlink(source, target)
    host = {'slug': slug, 'label': label, 'accession': '',
            'fasta': target, 'source': 'local', 'added': time.time()}
    with open(os.path.join(host_dir, 'host.json'), 'w') as fh:
        json.dump(host, fh, indent=2)
    return redirect(url_for('hosts_view', msg='Registered host genome %s.' % label))


@app.route('/hosts/<slug>/index', methods=['POST'])
def hosts_index(slug):
    """Pre-build the aligner indexes so the first project does not pay for them."""
    manifest = os.path.join(HOSTS_DIR, os.path.basename(slug), 'host.json')
    if not os.path.exists(manifest):
        abort(404)
    with open(manifest) as fh:
        host = json.load(fh)
    which = request.form.get('which') or 'both'
    threads = int(request.form.get('threads') or 16)
    # Same command builders the pipeline steps use, so an index built from here
    # is identical to one built on demand -- including the directory creation
    # and the post-build check.
    commands = []
    if which in ('both', 'bowtie2'):
        commands += steps_mod.build_bowtie2_index_commands(host, threads)
    if which in ('both', 'minimap2'):
        commands += steps_mod.build_minimap2_index_commands(host, threads)
    job_id = runner.launch_commands('Index host genome %s' % host['label'],
                                    commands, cwd=os.path.dirname(manifest),
                                    kind='index_host')
    return redirect(url_for('job_view', job_id=job_id))


@app.route('/project/<pid>/host', methods=['POST'])
def project_set_host(pid):
    proj = get_project_or_404(pid)
    slug = request.form.get('slug') or ''
    if not slug:
        proj.data['host'] = None
    else:
        manifest = os.path.join(HOSTS_DIR, os.path.basename(slug), 'host.json')
        if not os.path.exists(manifest):
            abort(404)
        with open(manifest) as fh:
            proj.data['host'] = json.load(fh)
    proj.save()
    return redirect(url_for('project_data', pid=pid, msg='Host genome updated.'))


# ==============================================================================
#  Jobs
# ==============================================================================

@app.route('/job/<job_id>')
def job_view(job_id):
    meta = runner.job_meta(job_id)
    if not meta:
        abort(404)
    return render_template('job.html', meta=meta,
                           status=runner.job_status(job_id),
                           marks=runner.step_marks(job_id))


@app.route('/api/job/<job_id>')
def api_job(job_id):
    meta = runner.job_meta(job_id)
    if not meta:
        return jsonify({'error': 'Unknown job.'}), 404
    return jsonify({
        'status': runner.job_status(job_id),
        'marks': runner.step_marks(job_id),
        'log': runner.read_log(job_id, tail_bytes=200000),
        'alive': runner.is_alive(job_id),
    })


@app.route('/job/<job_id>/stop', methods=['POST'])
def job_stop(job_id):
    runner.stop(job_id)
    return redirect(url_for('job_view', job_id=job_id))


@app.route('/job/<job_id>/script')
def job_script(job_id):
    path = os.path.join(runner.JOBS_DIR, os.path.basename(job_id), 'run.sh')
    if not os.path.exists(path):
        abort(404)
    return send_file(path, mimetype='text/plain')


@app.route('/jobs')
def jobs_view():
    jobs = []
    for entry in sorted(os.listdir(runner.JOBS_DIR), reverse=True):
        meta = runner.job_meta(entry)
        if meta:
            meta['status'] = runner.job_status(entry)
            jobs.append(meta)
    jobs.sort(key=lambda m: m.get('created', 0), reverse=True)
    return render_template('jobs.html', jobs=jobs[:100])


# ==============================================================================
#  Results
# ==============================================================================

@app.route('/project/<pid>/report')
def project_report(pid):
    proj = get_project_or_404(pid)
    reports = {}
    candidates = {
        'fastplong (long-read cleaning)': 'reports/fastplong.html',
        'fastp (short-read cleaning)': 'reports/fastp.html',
        'QUAST (assembly metrics)': 'reports/quast/report.html',
    }
    for label, rel in candidates.items():
        if os.path.exists(os.path.join(proj.path, rel)):
            reports[label] = rel

    multiqc_dir = os.path.join(proj.path, 'multiqc')
    if os.path.isdir(multiqc_dir):
        for name in sorted(os.listdir(multiqc_dir)):
            if name.endswith('.html'):
                reports['MultiQC (everything combined)'] = 'multiqc/%s' % name
                break

    busco = None
    busco_dir = os.path.join(proj.path, 'reports', 'busco', 'busco')
    if os.path.isdir(busco_dir):
        for entry in os.listdir(busco_dir):
            if entry.startswith('short_summary') and entry.endswith('.txt'):
                with open(os.path.join(busco_dir, entry)) as fh:
                    busco = fh.read()
                break

    return render_template('report.html', proj=proj, reports=reports,
                           busco=busco, metrics=quast_metrics(proj),
                           finals=final_assemblies(proj),
                           intermediates=intermediate_assemblies(proj),
                           read_stats=read_stats_table(proj))


def read_stats_table(proj):
    """seqkit's TSV, rendered as a table instead of a raw file link."""
    path = os.path.join(proj.path, 'reports', 'read_stats.tsv')
    if not os.path.exists(path):
        return None
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if parts and parts[0]:
                parts[0] = os.path.basename(parts[0])
                rows.append(parts)
    if len(rows) < 2:
        return None
    return {'header': rows[0], 'rows': rows[1:]}


def quast_metrics(proj):
    """Parse QUAST's TSV so the key numbers can be shown without an iframe."""
    path = os.path.join(proj.path, 'reports', 'quast', 'report.tsv')
    if not os.path.exists(path):
        return None
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if parts:
                rows.append(parts)
    if len(rows) < 2:
        return None
    keep = ('# contigs', 'Largest contig', 'Total length', 'GC (%)', 'N50',
            'N90', 'L50', "# N's per 100 kbp")
    header = rows[0]
    body = [r for r in rows[1:] if r[0] in keep]
    return {'header': header, 'rows': body}


def _entry(proj, rel, label, note='', final=False):
    path = os.path.join(proj.path, rel)
    if not os.path.exists(path):
        return None
    return {'label': label, 'rel': rel, 'note': note, 'final': final,
            'size': os.path.getsize(path)}


def final_assemblies(proj):
    """The assemblies the project is meant to deliver.

    A hybrid run produces *two* end products, not one, and neither supersedes
    the other: the pilon-polished long-read assembly carries the contiguity that
    only long reads can give, while the SPAdes assembly is built from the
    short reads with the polished assembly supplied as trusted contigs. Which
    one to use depends on whether contiguity or per-base accuracy matters more
    for the downstream analysis, so both are presented side by side.
    """
    out = []
    polished = _entry(
        proj, 'polish/polished.final.fasta', 'Polished long-read assembly',
        'Flye assembly corrected by the pilon rounds using the short reads. '
        'Best contiguity; long-range structure comes from the long reads.',
        final=True)
    spades = _entry(
        proj, 'hybrid/spades/scaffolds.fasta', 'Hybrid SPAdes assembly',
        'Built from the short reads, with the polished assembly passed as '
        'trusted contigs and the long reads as extra evidence. Best per-base '
        'accuracy in the regions the short reads cover.',
        final=True)

    if polished and spades:
        return [polished, spades]
    # Long-read-only or short-read-only projects deliver a single genome.
    if spades:
        spades['note'] = ('Assembled from the short reads. This is the final '
                          'genome for this project.')
        return [spades]
    if polished:
        return [polished]
    flye = _entry(proj, 'assembly/flye/assembly.fasta', 'Long-read assembly',
                  'Flye assembly. No short reads were available to polish it.',
                  final=True)
    return [flye] if flye else []


def intermediate_assemblies(proj):
    """Earlier stages, kept for comparison but not the deliverable."""
    finals = {a['rel'] for a in final_assemblies(proj)}
    out = []
    for rel, label in (('assembly/flye/assembly.fasta', 'Flye draft'),
                       ('hybrid/spades/contigs.fasta', 'SPAdes contigs')):
        entry = _entry(proj, rel, label)
        if entry and rel not in finals:
            out.append(entry)

    polish_dir = os.path.join(proj.path, 'polish')
    if os.path.isdir(polish_dir):
        for name in sorted(os.listdir(polish_dir)):
            rel = 'polish/%s/%s.fasta' % (name, name)
            if name.startswith('pilon_round_'):
                entry = _entry(proj, rel, 'pilon round %s' % name.rsplit('_', 1)[1])
                if entry:
                    out.append(entry)
    return out


def assembly_files(proj):
    """Everything downloadable, finals first. Used by the results ZIP."""
    return final_assemblies(proj) + intermediate_assemblies(proj)


@app.route('/project/<pid>/file/<path:relpath>')
def project_file(pid, relpath):
    proj = get_project_or_404(pid)
    return send_from_directory(proj.path, relpath)


@app.route('/project/<pid>/download')
def project_download(pid):
    """Zip the small stuff only: reports and assemblies, never the read files."""
    proj = get_project_or_404(pid)
    staging = os.path.join(proj.path, '_results')
    shutil.rmtree(staging, ignore_errors=True)
    os.makedirs(staging, exist_ok=True)
    for rel in ('reports',):
        source = os.path.join(proj.path, rel)
        if os.path.isdir(source):
            shutil.copytree(source, os.path.join(staging, rel))
    for item in assembly_files(proj):
        target = os.path.join(staging, 'assemblies', os.path.basename(item['rel']))
        os.makedirs(os.path.dirname(target), exist_ok=True)
        shutil.copy2(os.path.join(proj.path, item['rel']), target)
    archive = shutil.make_archive(
        os.path.join(proj.path, '%s_results' % proj.id), 'zip', staging)
    shutil.rmtree(staging, ignore_errors=True)
    return send_file(archive, as_attachment=True)


# ==============================================================================
#  System status
# ==============================================================================

@app.route('/api/system_status')
def system_status():
    import psutil
    disk = psutil.disk_usage(BASE_DIR)
    return jsonify({
        'cpu_percent': psutil.cpu_percent(interval=0.3),
        'cpu_count': psutil.cpu_count(),
        'mem_percent': psutil.virtual_memory().percent,
        'mem_total': psutil.virtual_memory().total,
        'mem_used': psutil.virtual_memory().used,
        'disk_free': disk.free,
        'disk_percent': disk.percent,
        'load': os.getloadavg(),
    })


if __name__ == '__main__':
    # threaded=True matters: the chunked uploader sends several chunks at once
    # and the log poller must not queue behind them.
    app.run(debug=False, host='0.0.0.0', port=6971, threaded=True)
