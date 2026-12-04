"""Project data model for the Genome Assembly module.

A *project* is the unit of work: one assembly effort for one sample or species.
It owns a directory under ``projects/`` holding every intermediate and final
file, plus a ``project.json`` manifest that records the declared data types, the
per-step parameters and the per-step status.

The guiding constraint: read files are never copied into job directories. A
single Illumina library here is ~28 GB compressed and long-read datasets can be
far larger, so registered files are referenced by absolute path (or symlinked)
and jobs only ever hold logs and status.
"""

import json
import os
import shutil
import time
import uuid

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJECTS_DIR = os.path.join(BASE_DIR, 'projects')
HOSTS_DIR = os.path.join(BASE_DIR, 'hosts')
JOBS_DIR = os.path.join(BASE_DIR, 'jobs')
INCOMING_DIR = os.path.join(BASE_DIR, 'incoming')

for _d in (PROJECTS_DIR, HOSTS_DIR, JOBS_DIR, INCOMING_DIR):
    os.makedirs(_d, exist_ok=True)


# --- Status vocabulary shared by steps and jobs -------------------------------
PENDING = 'PENDING'
RUNNING = 'RUNNING'
DONE = 'DONE'
FAILED = 'FAILED'
SKIPPED = 'SKIPPED'


# --- Declared data types ------------------------------------------------------
# Each long-read type maps onto the exact flags the downstream tools expect.
# This table is the single place where "what kind of data is this?" turns into
# "which command line do we build?".
LONG_READ_TYPES = {
    'ont_raw': {
        'label': 'Nanopore — regular / pre-Guppy5 (<20% error)',
        'flye': '--nano-raw',
        'minimap2': 'map-ont',
        'spades': '--nanopore',
        'needs_qc': True,
        'polish_recommended': True,
    },
    'ont_hq': {
        'label': 'Nanopore — high quality, Guppy5+ SUP or Q20 (<5% error)',
        'flye': '--nano-hq',
        'minimap2': 'map-ont',
        'spades': '--nanopore',
        'needs_qc': True,
        'polish_recommended': True,
    },
    'ont_corr': {
        'label': 'Nanopore — corrected by another method (<3% error)',
        'flye': '--nano-corr',
        'minimap2': 'map-ont',
        'spades': '--nanopore',
        'needs_qc': False,
        'polish_recommended': False,
    },
    'pb_clr': {
        'label': 'PacBio — regular CLR (<20% error)',
        'flye': '--pacbio-raw',
        'minimap2': 'map-pb',
        'spades': '--pacbio',
        'needs_qc': True,
        'polish_recommended': True,
    },
    'pb_hifi': {
        'label': 'PacBio — HiFi (<1% error)',
        'flye': '--pacbio-hifi',
        'minimap2': 'map-hifi',
        'spades': '--pacbio',
        'needs_qc': False,
        'polish_recommended': False,
    },
    'pb_corr': {
        'label': 'PacBio — corrected by another method (<3% error)',
        'flye': '--pacbio-corr',
        'minimap2': 'map-pb',
        'spades': '--pacbio',
        'needs_qc': False,
        'polish_recommended': False,
    },
}

SHORT_READ_TYPES = {
    'illumina_pe': {
        'label': 'Illumina — paired-end',
        'paired': True,
        'spades_flags': ['-1', '-2'],
        'pilon_bam': '--frags',
    },
    'illumina_se': {
        'label': 'Illumina — single-end',
        'paired': False,
        'spades_flags': ['-s'],
        'pilon_bam': '--unpaired',
    },
    'iontorrent': {
        'label': 'IonTorrent',
        'paired': False,
        'spades_flags': ['-s'],
        'pilon_bam': '--unpaired',
    },
    'sanger': {
        'label': 'Sanger',
        'paired': False,
        'spades_flags': ['--sanger'],
        'pilon_bam': None,
    },
}


def _atomic_write_json(path, payload):
    """Write JSON via temp file + rename so a crash never truncates the manifest."""
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(payload, fh, indent=2, sort_keys=False)
    os.replace(tmp, path)


def _slugify(text):
    keep = []
    for ch in text.strip():
        if ch.isalnum():
            keep.append(ch)
        elif ch in ' _-.':
            keep.append('_')
    slug = ''.join(keep).strip('_')
    return slug or 'project'


class Project:
    """One assembly effort, backed by projects/<pid>/project.json."""

    def __init__(self, data, path):
        self.data = data
        self.path = path

    # --- lifecycle -----------------------------------------------------------
    @classmethod
    def create(cls, name, description='', author=''):
        pid = '%s_%s' % (_slugify(name), uuid.uuid4().hex[:6])
        path = os.path.join(PROJECTS_DIR, pid)
        os.makedirs(path, exist_ok=True)
        data = {
            'id': pid,
            'name': name,
            'description': description,
            # Who is responsible for the project. Carried into the MultiQC
            # report so a shared HTML file still says who produced it.
            'author': author,
            'created': time.time(),
            # Global defaults. Sixteen of the box's thirty-two cores, so two
            # jobs can coexist without fighting; every step can override it.
            'threads': 16,
            'memory_gb': 500,
            'genome_size': '30m',
            'long_reads': None,     # {'type': 'ont_raw', 'files': [...]}
            'short_reads': None,    # {'type': 'illumina_pe', 'r1': ..., 'r2': ..., 'files': [...]}
            'host': None,           # {'slug': ..., 'label': ..., 'fasta': ...}
            'steps': {},            # step_id -> {'status', 'params', 'job_id', 'finished'}
        }
        proj = cls(data, path)
        proj.save()
        for sub in ('reads', 'clean', 'hostfree', 'assembly', 'polish',
                    'hybrid', 'reports', 'logs'):
            os.makedirs(os.path.join(path, sub), exist_ok=True)
        return proj

    @classmethod
    def load(cls, pid):
        path = os.path.join(PROJECTS_DIR, pid)
        manifest = os.path.join(path, 'project.json')
        if not os.path.exists(manifest):
            return None
        with open(manifest) as fh:
            return cls(json.load(fh), path)

    @classmethod
    def list_all(cls):
        out = []
        for entry in sorted(os.listdir(PROJECTS_DIR)):
            proj = cls.load(entry)
            if proj:
                out.append(proj)
        out.sort(key=lambda p: p.data.get('created', 0), reverse=True)
        return out

    def save(self):
        _atomic_write_json(os.path.join(self.path, 'project.json'), self.data)

    def delete(self):
        shutil.rmtree(self.path, ignore_errors=True)

    # --- convenience accessors ----------------------------------------------
    @property
    def id(self):
        return self.data['id']

    @property
    def name(self):
        return self.data['name']

    @property
    def threads(self):
        return int(self.data.get('threads', 16))

    # --- declared data -------------------------------------------------------
    @property
    def long_type(self):
        lr = self.data.get('long_reads')
        return lr.get('type') if lr else None

    @property
    def short_type(self):
        sr = self.data.get('short_reads')
        return sr.get('type') if sr else None

    @property
    def long_spec(self):
        return LONG_READ_TYPES.get(self.long_type) or {}

    @property
    def short_spec(self):
        return SHORT_READ_TYPES.get(self.short_type) or {}

    @property
    def has_long(self):
        return bool(self.long_type and self.data['long_reads'].get('files'))

    @property
    def has_short(self):
        return bool(self.short_type and (
            self.data['short_reads'].get('r1') or self.data['short_reads'].get('files')))

    @property
    def has_host(self):
        host = self.data.get('host')
        return bool(host and host.get('fasta') and os.path.exists(host['fasta']))

    @property
    def is_paired(self):
        return bool(self.short_spec.get('paired'))

    def route(self):
        """Which of the four pipeline shapes this project follows."""
        if self.has_long and self.has_short:
            return 'hybrid'
        if self.has_long:
            return 'long_only'
        if self.has_short:
            return 'short_only'
        return 'empty'

    # --- step bookkeeping ----------------------------------------------------
    def step_state(self, step_id):
        return self.data['steps'].get(step_id, {'status': PENDING, 'params': {}})

    def step_status(self, step_id):
        return self.step_state(step_id).get('status', PENDING)

    def step_params(self, step_id):
        return self.step_state(step_id).get('params', {}) or {}

    def set_step(self, step_id, **fields):
        state = self.data['steps'].setdefault(
            step_id, {'status': PENDING, 'params': {}})
        state.update(fields)
        self.save()
        return state

    def resolve_threads(self, params):
        """Step-level thread override, falling back to the project default."""
        value = params.get('threads')
        try:
            value = int(value)
        except (TypeError, ValueError):
            return self.threads
        return value if value > 0 else self.threads
