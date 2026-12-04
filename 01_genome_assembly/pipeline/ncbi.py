"""Public-archive search and download: sequencing runs and reference genomes.

Read metadata comes from the ENA portal API rather than Entrez because it
returns the direct FASTQ URLs, the byte sizes and the MD5 sums in one request,
which is exactly what is needed both to show a useful table and to download the
files quickly.

Downloading straight from the ENA mirror with aria2c and several parallel
connections is normally much faster than `prefetch` + `fasterq-dump`, and it
skips the SRA-to-FASTQ conversion entirely. `fasterq-dump` stays available as a
fallback for runs the mirror does not carry.
"""

import json
import os
import re
import shlex
import subprocess
import urllib.parse
import urllib.request

from .steps import Command, tool

ENA_PORTAL = 'https://www.ebi.ac.uk/ena/portal/api'

# sra-tools 3.x lives in its own environment: the main one is pinned to a zlib
# that rules 3.x out. Fall back to whatever the main environment carries if that
# environment was never built.
SRA_BIN = '/path/to/home/miniconda3/envs/genomeasm_sra/bin'


def sra_tool(name):
    candidate = os.path.join(SRA_BIN, name)
    return candidate if os.path.exists(candidate) else tool(name)

RUN_FIELDS = [
    'run_accession', 'study_accession', 'sample_accession', 'scientific_name',
    'instrument_platform', 'instrument_model', 'library_layout',
    'library_strategy', 'library_source', 'read_count', 'base_count',
    'fastq_ftp', 'fastq_bytes', 'fastq_md5',
]

# Accession shapes that the file-report endpoint accepts directly.
_DIRECT_ACCESSION = re.compile(
    r'^(?:[EDS]RR\d+|[EDS]RX\d+|[EDS]RP\d+|[EDS]RS\d+|PRJ[EDN][A-Z]\d+|SAM[EDN][A-Z]?\d+)$',
    re.IGNORECASE)

GENOME_ACCESSION = re.compile(r'^GC[AF]_\d+\.\d+$', re.IGNORECASE)


class ArchiveError(Exception):
    pass


def _fetch(url, timeout=60):
    req = urllib.request.Request(url, headers={'User-Agent': 'GenomeAssembly/1.0'})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode('utf-8', errors='replace')
    except Exception as exc:  # noqa: BLE001 - message goes straight to the UI
        raise ArchiveError('Could not reach the ENA portal: %s' % exc)


def _parse_tsv(text):
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        return []
    header = lines[0].split('\t')
    rows = []
    for line in lines[1:]:
        values = line.split('\t')
        values += [''] * (len(header) - len(values))
        rows.append(dict(zip(header, values)))
    return rows


# ==============================================================================
#  Sequencing runs
# ==============================================================================

def search_runs(term, limit=100):
    """Look up sequencing runs by accession, project or species name."""
    term = (term or '').strip()
    if not term:
        return []

    accessions = [t for t in re.split(r'[\s,;]+', term) if t]
    if accessions and all(_DIRECT_ACCESSION.match(a) for a in accessions):
        # The file-report endpoint takes exactly one accession per request, so
        # a multi-accession query is several requests merged. A study or sample
        # accession expands to all of its runs on its own.
        rows, seen = [], set()
        for accession in accessions:
            url = ('%s/filereport?accession=%s&result=read_run&fields=%s'
                   '&format=tsv&limit=%d'
                   % (ENA_PORTAL, urllib.parse.quote(accession),
                      ','.join(RUN_FIELDS), limit))
            for row in _parse_tsv(_fetch(url)):
                key = row.get('run_accession')
                if key and key not in seen:
                    seen.add(key)
                    rows.append(row)
    else:
        query = 'tax_name("%s")' % term.replace('"', '')
        url = '%s/search?result=read_run&query=%s&fields=%s&format=tsv&limit=%d' % (
            ENA_PORTAL, urllib.parse.quote(query), ','.join(RUN_FIELDS), limit)
        rows = _parse_tsv(_fetch(url))

    for row in rows:
        row['files'] = _split_files(row)
        row['total_bytes'] = sum(f['bytes'] for f in row['files'])
        row['suggested_type'] = suggest_read_type(row)
    return rows


def _split_files(row):
    """Turn ENA's semicolon-separated FTP/size/md5 triplets into file records."""
    urls = [u for u in (row.get('fastq_ftp') or '').split(';') if u]
    sizes = (row.get('fastq_bytes') or '').split(';')
    md5s = (row.get('fastq_md5') or '').split(';')
    files = []
    for i, url in enumerate(urls):
        try:
            size = int(sizes[i])
        except (IndexError, ValueError):
            size = 0
        files.append({
            'url': 'https://' + url if not url.startswith('http') else url,
            'name': url.rsplit('/', 1)[-1],
            'bytes': size,
            'md5': md5s[i] if i < len(md5s) else '',
        })
    return files


def suggest_read_type(row):
    """Map ENA platform metadata onto this module's declared read types."""
    platform = (row.get('instrument_platform') or '').upper()
    layout = (row.get('library_layout') or '').upper()
    model = (row.get('instrument_model') or '').upper()
    if 'NANOPORE' in platform:
        return 'ont_raw'
    if 'PACBIO' in platform:
        # Revio and Sequel II in CCS mode produce HiFi; CLR is the older default.
        return 'pb_hifi' if ('REVIO' in model or 'HIFI' in model) else 'pb_clr'
    if 'ION' in platform:
        return 'iontorrent'
    if 'ILLUMINA' in platform or 'DNBSEQ' in platform or 'BGISEQ' in platform:
        return 'illumina_pe' if layout == 'PAIRED' else 'illumina_se'
    return 'illumina_pe' if layout == 'PAIRED' else 'illumina_se'


def download_run_commands(run, dest_dir, method='aria2', connections=16, threads=8):
    """Commands that fetch one run's FASTQ files into ``dest_dir``."""
    os.makedirs(dest_dir, exist_ok=True)
    q = shlex.quote
    accession = run['run_accession']
    commands = []

    if method == 'aria2' and run.get('files'):
        for f in run['files']:
            commands.append(Command(
                argv=[tool('aria2c'), '--dir', dest_dir, '--out', f['name'],
                      '--max-connection-per-server', str(connections),
                      '--split', str(connections),
                      '--min-split-size', '5M',
                      '--continue=true', '--auto-file-renaming=false',
                      '--summary-interval', '30',
                      f['url']],
                label='Download %s (%s)' % (f['name'], human_size(f['bytes']))))
            if f.get('md5'):
                commands.append(Command(
                    shell='echo %s | md5sum -c -' % q('%s  %s' % (
                        f['md5'], os.path.join(dest_dir, f['name']))),
                    label='Verify checksum of %s' % f['name']))
    else:
        # SRA route: prefetch the archive, then convert. --split-3 matches the
        # Galaxy workflow's fasterq_dump settings.
        commands.append(Command(
            argv=[sra_tool('prefetch'), '--max-size', 'u', '--output-directory',
                  dest_dir, accession],
            label='Prefetch %s from SRA' % accession))
        commands.append(Command(
            argv=[sra_tool('fasterq-dump'), '--split-3', '--skip-technical',
                  '--threads', str(threads), '--outdir', dest_dir,
                  os.path.join(dest_dir, accession)],
            label='Convert %s to FASTQ' % accession))
        commands.append(Command(
            shell='for f in %s/%s*.fastq; do [ -e "$f" ] && gzip -f "$f"; done'
                  % (q(dest_dir), accession),
            label='Compress FASTQ output'))
        commands.append(Command(
            shell='rm -rf %s' % q(os.path.join(dest_dir, accession)),
            label='Remove the intermediate SRA archive'))
    return commands


def download_url_commands(url, dest_dir, filename=None, connections=16):
    """Fetch an arbitrary URL (the paste-a-link lane)."""
    os.makedirs(dest_dir, exist_ok=True)
    name = filename or url.rsplit('/', 1)[-1].split('?')[0] or 'download.dat'
    return [Command(
        argv=[tool('aria2c'), '--dir', dest_dir, '--out', name,
              '--max-connection-per-server', str(connections),
              '--split', str(connections), '--min-split-size', '5M',
              '--continue=true', '--auto-file-renaming=false',
              '--summary-interval', '30', url],
        label='Download %s' % name)]


# ==============================================================================
#  Reference genomes
# ==============================================================================

def search_genomes(term, limit=40, reference_only=False):
    """Look up assemblies by taxon name or by GCA/GCF accession."""
    term = (term or '').strip()
    if not term:
        return []

    datasets = tool('datasets')
    if not os.path.exists(datasets):
        raise ArchiveError('The NCBI datasets CLI is not installed in the '
                           'genomeasm environment yet.')

    if GENOME_ACCESSION.match(term):
        argv = [datasets, 'summary', 'genome', 'accession', term]
    else:
        argv = [datasets, 'summary', 'genome', 'taxon', term]
        if reference_only:
            argv.append('--reference')
    argv += ['--limit', str(limit)]

    try:
        proc = subprocess.run(argv, capture_output=True, text=True, timeout=120,
                              env={'PATH': '/usr/bin:/bin',
                                   'HOME': os.path.expanduser('~')})
    except subprocess.TimeoutExpired:
        raise ArchiveError('The NCBI datasets query timed out.')
    if proc.returncode != 0:
        raise ArchiveError(proc.stderr.strip() or 'NCBI datasets returned an error.')

    try:
        payload = json.loads(proc.stdout or '{}')
    except json.JSONDecodeError:
        raise ArchiveError('Could not parse the response from NCBI datasets.')

    out = []
    for report in payload.get('reports', []):
        info = report.get('assembly_info') or {}
        stats = report.get('assembly_stats') or {}
        organism = report.get('organism') or {}
        out.append({
            'accession': report.get('accession', ''),
            'name': info.get('assembly_name', ''),
            'level': info.get('assembly_level', ''),
            'organism': organism.get('organism_name', ''),
            'common_name': organism.get('common_name', ''),
            'tax_id': organism.get('tax_id', ''),
            'release_date': info.get('release_date', ''),
            'submitter': info.get('submitter', ''),
            'is_reference': (info.get('refseq_category') == 'reference genome'),
            'total_length': int(stats.get('total_sequence_length') or 0),
            'contig_n50': int(stats.get('contig_n50') or 0),
            'scaffold_n50': int(stats.get('scaffold_n50') or 0),
            'num_contigs': int(stats.get('number_of_contigs') or 0),
        })
    return out


def download_genome_commands(accession, dest_dir, slug):
    """Fetch an assembly and normalise it to ``<dest_dir>/genome.fna.gz``."""
    os.makedirs(dest_dir, exist_ok=True)
    q = shlex.quote
    zip_path = os.path.join(dest_dir, '%s.zip' % slug)
    return [
        Command(argv=[tool('datasets'), 'download', 'genome', 'accession',
                      accession, '--include', 'genome', '--filename', zip_path],
                label='Download %s from NCBI' % accession),
        Command(shell='cd %s && unzip -o %s' % (q(dest_dir), q(zip_path)),
                label='Unpack the archive'),
        # datasets nests the FASTA under ncbi_dataset/data/<accession>/; pull it
        # out to a predictable path so the index steps do not have to guess.
        Command(shell='find %s -name "*_genomic.fna" -not -name "*_from_*" '
                      '-print -quit | xargs -r -I{} sh -c \'gzip -c "{}" > %s\''
                      % (q(os.path.join(dest_dir, 'ncbi_dataset')),
                         q(os.path.join(dest_dir, 'genome.fna.gz'))),
                label='Extract and compress the genome FASTA'),
        Command(shell='rm -rf %s %s' % (q(zip_path),
                                        q(os.path.join(dest_dir, 'ncbi_dataset'))),
                label='Clean up'),
        Command(shell='ls -lh %s' % q(os.path.join(dest_dir, 'genome.fna.gz')),
                label='Confirm the result'),
    ]


# ==============================================================================
#  Helpers
# ==============================================================================

def human_size(num):
    if not num:
        return '-'
    value = float(num)
    for unit in ('B', 'KB', 'MB', 'GB', 'TB'):
        if value < 1024 or unit == 'TB':
            return '%.1f %s' % (value, unit) if unit != 'B' else '%d B' % value
        value /= 1024
    return '%.1f TB' % value
