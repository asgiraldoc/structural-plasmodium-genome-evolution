"""Declarative registry of pipeline steps and the options each tool exposes.

Every step declares:

* ``applies(project)``  -- whether the step is relevant for the data the user
  declared. This is what makes the pipeline reshape itself between the
  long-only / short-only / hybrid / HiFi routes instead of forcing one fixed
  chain on every project.
* ``options(project)``  -- the tool's real command-line options, split into
  basic and advanced. The HTML form is generated from this list, so adding a
  flag later means adding one ``Opt`` here and touching no template.
* ``build(project, params)`` -- the concrete commands to run.

Option help strings are taken from the tools' own ``--help`` output so what the
web form says matches what the binary actually does.
"""

import os
import shlex
import subprocess

from .project import LONG_READ_TYPES

ENV = '/path/to/home/miniconda3/envs/genomeasm'
BIN = os.path.join(ENV, 'bin')

# BUSCO lives in its own environment: its biopython/hmmer stack conflicts with
# the SPAdes and QUAST pins here. It is invoked by absolute path, the same
# pattern the main lab suite already uses for MKado and HmtG-PacBio.
#
# The job runner restricts PATH to the genomeasm env's bin (see runner.py).
# BUSCO needs its own bin dir ahead of that: its noarch entry script (shebang
# '#!/usr/bin/env python3') otherwise resolves to genomeasm's python3 and
# fails with "No module named 'busco'", and even once that resolves, BUSCO
# shells out to bbtools/augustus/metaeuk/hmmer/sepp by bare name via PATH, all
# of which only exist inside this env.
BUSCO_ENV = '/path/to/home/miniconda3/envs/BUSCO'
BUSCO_ENV_BIN = os.path.join(BUSCO_ENV, 'bin')
BUSCO_BIN = os.path.join(BUSCO_ENV_BIN, 'busco')

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HOSTS_DIR = os.path.join(BASE_DIR, 'hosts')


def tool(name):
    """Absolute path to a binary in the module's environment."""
    return os.path.join(BIN, name)


_SUBCOMMAND_CACHE = {}


def check_subcommand(binary, subcommand):
    """Return an error message if ``binary`` does not support ``subcommand``.

    Conda environments can end up with the wrong build of a tool: several
    packages ship their own ``bin/samtools``, and whichever is unpacked last
    wins, which is how this environment briefly ran a 2013-era samtools with no
    ``fastq`` subcommand while conda's metadata claimed 1.21. Probing at launch
    turns that into an instant, readable error instead of a pipeline that dies
    half an hour into a mapping run.
    """
    key = (binary, subcommand)
    if key in _SUBCOMMAND_CACHE:
        return _SUBCOMMAND_CACHE[key]

    path = tool(binary)
    error = None
    if not os.path.exists(path):
        error = '%s is not installed in %s.' % (binary, BIN)
    else:
        try:
            proc = subprocess.run([path, subcommand, '--help'],
                                  capture_output=True, text=True, timeout=20,
                                  env={'PATH': '%s:/usr/bin:/bin' % BIN})
            combined = (proc.stdout or '') + (proc.stderr or '')
            if 'unrecognized command' in combined.lower():
                error = ('The %s in %s is too old: it has no "%s" subcommand. '
                         'Another conda package has overwritten it; reinstall '
                         'with: conda install --force-reinstall -n genomeasm '
                         '-c bioconda %s' % (binary, BIN, subcommand, binary))
        except (OSError, subprocess.SubprocessError):
            error = 'Could not run %s.' % path

    _SUBCOMMAND_CACHE[key] = error
    return error


# ==============================================================================
#  Option and command descriptors
# ==============================================================================

class Opt:
    """One command-line option, rendered as one form field."""

    def __init__(self, name, label, type='text', default=None, choices=None,
                 help='', advanced=False, min=None, max=None, unit='',
                 warn='', placeholder=''):
        self.name = name
        self.label = label
        self.type = type            # int|float|text|bool|choice|multichoice
        self.default = default
        self.choices = choices or []   # list of (value, label)
        self.help = help
        self.advanced = advanced
        self.min = min
        self.max = max
        self.unit = unit
        self.warn = warn            # persistent caveat shown under the field
        self.placeholder = placeholder

    def as_dict(self):
        return {
            'name': self.name, 'label': self.label, 'type': self.type,
            'default': self.default, 'choices': self.choices, 'help': self.help,
            'advanced': self.advanced, 'min': self.min, 'max': self.max,
            'unit': self.unit, 'warn': self.warn, 'placeholder': self.placeholder,
        }


def threads_opt(help='Number of parallel threads.', default=None, max=32, warn=''):
    return Opt('threads', 'Threads', 'int', default=default, min=1, max=max,
               help=help + ' Leave empty to inherit the project default.',
               warn=warn)


class Command:
    """A single command in a step: either an argv list or a shell pipeline."""

    def __init__(self, argv=None, shell=None, label='', cwd=None,
                 stdout=None, env=None):
        self.argv = argv
        self.shell = shell
        self.label = label
        self.cwd = cwd
        self.stdout = stdout        # redirect stdout to this path
        self.env = env or {}

    def display(self):
        if self.shell:
            return self.shell
        line = ' '.join(shlex.quote(a) for a in self.argv)
        if self.stdout:
            line += ' > %s' % shlex.quote(self.stdout)
        return line


# ==============================================================================
#  Input resolution
# ==============================================================================
# Each step consumes "the most processed version of its input that will exist by
# the time it runs". That last part matters: when several steps are queued in
# one job, the later ones are built before the earlier ones have produced
# anything, so resolution cannot be based on what is currently on disk. It is
# based on the *plan* instead -- the steps already finished plus the ones
# scheduled to run ahead of this one in the same job.

class Ctx:
    """Which steps will have completed by the time the current one starts."""

    def __init__(self, proj, completed=None):
        self.proj = proj
        if completed is None:
            # Outside a launch (rendering the page, listing outputs) fall back
            # to the steps the project has actually finished.
            completed = {sid for sid, state in proj.data.get('steps', {}).items()
                         if state.get('status') == 'DONE'}
        self.completed = set(completed)

    def has_run(self, step_id):
        return step_id in self.completed

    def with_step(self, step_id):
        return Ctx(self.proj, self.completed | {step_id})


def _ctx(proj, ctx):
    return ctx if ctx is not None else Ctx(proj)


def sampled_long_path(proj):
    return os.path.join(proj.path, 'sampled', 'long.sampled.fastq.gz')


def sampled_short_paths(proj):
    """(r1, r2) of the sampled short reads; r2 is None for single-end."""
    d = os.path.join(proj.path, 'sampled')
    if proj.is_paired:
        return (os.path.join(d, 'short_1.sampled.fastq.gz'),
                os.path.join(d, 'short_2.sampled.fastq.gz'))
    return os.path.join(d, 'short.sampled.fastq.gz'), None


def current_long_reads(proj, ctx=None):
    """Long reads at their most advanced stage: host-free > clean > sampled > raw."""
    ctx = _ctx(proj, ctx)
    if ctx.has_run('host_long'):
        return [os.path.join(proj.path, 'hostfree', 'long.parasite.fastq.gz')]
    if ctx.has_run('clean_long'):
        return [os.path.join(proj.path, 'clean', 'long.clean.fastq.gz')]
    if ctx.has_run('sample_reads'):
        return [sampled_long_path(proj)]
    lr = proj.data.get('long_reads') or {}
    return list(lr.get('files') or [])


def current_short_reads(proj, ctx=None):
    """Short reads as (r1, r2); r2 is None for single-end libraries."""
    ctx = _ctx(proj, ctx)
    if ctx.has_run('host_short'):
        if proj.is_paired:
            return (os.path.join(proj.path, 'hostfree', 'short.parasite_1.fq.gz'),
                    os.path.join(proj.path, 'hostfree', 'short.parasite_2.fq.gz'))
        return os.path.join(proj.path, 'hostfree', 'short.parasite.fq.gz'), None
    if ctx.has_run('clean_short'):
        if proj.is_paired:
            return (os.path.join(proj.path, 'clean', 'short_1.clean.fastq.gz'),
                    os.path.join(proj.path, 'clean', 'short_2.clean.fastq.gz'))
        return os.path.join(proj.path, 'clean', 'short.clean.fastq.gz'), None
    if ctx.has_run('sample_reads') and proj.short_type != 'sanger':
        return sampled_short_paths(proj)
    sr = proj.data.get('short_reads') or {}
    return sr.get('r1'), sr.get('r2')


def flye_assembly(proj):
    return os.path.join(proj.path, 'assembly', 'flye', 'assembly.fasta')


def polished_assembly(proj):
    return os.path.join(proj.path, 'polish', 'polished.final.fasta')


def spades_assembly(proj):
    return os.path.join(proj.path, 'hybrid', 'spades', 'scaffolds.fasta')


def latest_polished(proj, ctx=None):
    """The polished FASTA when polishing is planned, otherwise the Flye draft."""
    ctx = _ctx(proj, ctx)
    if ctx.has_run('polish_pilon'):
        return polished_assembly(proj)
    if ctx.has_run('assemble_flye'):
        return flye_assembly(proj)
    return None


def best_assembly(proj, ctx=None):
    """The most refined assembly that will exist, for the evaluation steps."""
    ctx = _ctx(proj, ctx)
    if ctx.has_run('assemble_spades'):
        return spades_assembly(proj)
    return latest_polished(proj, ctx)


def planned_assemblies(proj, ctx=None):
    """Every assembly the project will have produced, oldest stage first."""
    ctx = _ctx(proj, ctx)
    items = []
    if ctx.has_run('assemble_flye'):
        items.append((flye_assembly(proj), 'Flye_draft'))
    if ctx.has_run('polish_pilon'):
        items.append((polished_assembly(proj), 'Polished_pilon'))
    if ctx.has_run('assemble_spades'):
        items.append((spades_assembly(proj), 'SPAdes_scaffolds'))
    return items


# ==============================================================================
#  Steps
# ==============================================================================

class Step:
    id = ''
    title = ''
    tool_name = ''
    icon = 'fa-solid fa-gear'
    description = ''

    def applies(self, proj):
        return True

    def options(self, proj):
        return []

    def build(self, proj, params, ctx=None):
        raise NotImplementedError

    def validate(self, proj, params, ctx=None):
        """Return a list of blocking error messages; empty means good to go."""
        return []

    def outputs(self, proj):
        """Files worth surfacing on the project page once the step is done."""
        return []

    # -- helpers ------------------------------------------------------------
    def as_dict(self, proj):
        return {
            'id': self.id, 'title': self.title, 'tool': self.tool_name,
            'icon': self.icon, 'description': self.description,
            'options': [o.as_dict() for o in self.options(proj)],
        }


# --- 0. Read sampling ---------------------------------------------------------

def parse_size(text):
    """'30m' / '2.6g' / '25000000' -> number of bases, or None if unparseable."""
    t = str(text or '').strip().lower().replace('b', '')
    mult = {'k': 10 ** 3, 'm': 10 ** 6, 'g': 10 ** 9}.get(t[-1:], 1)
    if t[-1:] in ('k', 'm', 'g'):
        t = t[:-1]
    try:
        return int(float(t) * mult)
    except ValueError:
        return None


class SampleReadsStep(Step):
    id = 'sample_reads'
    title = 'Read sampling'
    tool_name = 'filtlong + rasusa'
    icon = 'fa-solid fa-shuffle'
    description = ('Optional first step for very large datasets. Either use all '
                   'the data as it is, or reduce it to a target coverage: long '
                   'reads keep the longest ones (filtlong), short reads are '
                   'sampled at random with a reproducible seed (rasusa). '
                   'Everything downstream, QC included, then works on the '
                   'reduced files.')

    def applies(self, proj):
        return proj.has_long or proj.has_short

    def options(self, proj):
        opts = [
            Opt('mode', 'Data to use', 'choice', default='all',
                choices=[('all', 'All the data (no sampling)'),
                         ('sample', 'Sample to a target coverage')],
                help='"All" links the original files so later steps treat both '
                     'cases the same way; nothing is copied or reduced.'),
            Opt('genome_size', 'Genome size for coverage', 'text',
                default=proj.data.get('genome_size', '30m'), placeholder='e.g. 30m',
                help='Coverage is computed against this size. Haemosporidian '
                     'genomes are roughly 20-30 Mb. Raw reads still contain any '
                     'host DNA, so the coverage is of everything in the file.'),
            threads_opt(max=32),
        ]
        if proj.has_long:
            opts += [
                Opt('long_cov', 'Long-read coverage cap', 'int', default=200, unit='X',
                    help='Keep the longest reads until this coverage is reached '
                         '(filtlong --target_bases). 0 applies only the minimum '
                         'length. If the data has less coverage than this, '
                         'everything above the minimum length is kept.'),
                Opt('long_min_len', 'Minimum long-read length', 'int', default=1000, unit='bp',
                    help='Reads shorter than this are dropped before ranking '
                         '(filtlong --min_length).'),
                Opt('length_weight', 'Length weight', 'float', default=10, advanced=True,
                    help='filtlong --length_weight. Higher values favour length '
                         'over read quality when ranking.'),
            ]
        if proj.has_short and proj.short_type != 'sanger':
            opts.append(Opt(
                'short_cov', 'Short-read coverage', 'int', default=250, unit='X',
                help='Random subsample of the library down to this coverage '
                     '(rasusa --coverage). Pairs stay together.'))
            opts.append(Opt(
                'seed', 'Random seed', 'int', default=11,
                help='Seed for the random short-read sampling; the same seed on '
                     'the same data gives the same reads.'))
        return opts

    def validate(self, proj, params, ctx=None):
        errors = []
        if (params.get('mode') or 'all') != 'sample':
            return errors
        size = parse_size(params.get('genome_size'))
        if not size or size <= 0:
            errors.append('Genome size must look like 30m, 2.6g or a plain number of bases.')
        if proj.has_long and not os.path.exists(tool('filtlong')):
            errors.append('filtlong is not installed in %s.' % BIN)
        if proj.has_short and proj.short_type != 'sanger':
            if not os.path.exists(tool('rasusa')):
                errors.append('rasusa is not installed in %s.' % BIN)
            if not params.get('short_cov'):
                errors.append('Short-read coverage is required when sampling.')
        return errors

    def build(self, proj, params, ctx=None):
        out_dir = os.path.join(proj.path, 'sampled')
        os.makedirs(out_dir, exist_ok=True)
        q = shlex.quote
        sample = (params.get('mode') or 'all') == 'sample'
        threads = proj.resolve_threads(params)
        commands = []

        # A previous "all the data" run leaves symlinks to the ORIGINAL files in
        # sampled/. Writing through one would truncate the raw reads, so remove
        # every output path (links included) before anything is written.
        stale = [sampled_long_path(proj)] + [p for p in sampled_short_paths(proj) if p]
        commands.append(Command(
            shell='rm -f %s' % ' '.join(q(p) for p in stale),
            label='Clear previous sampling outputs (links only, never the originals)'))

        if proj.has_long:
            reads = list((proj.data.get('long_reads') or {}).get('files') or [])
            out = sampled_long_path(proj)
            joined = ' '.join(q(r) for r in reads)
            if not sample:
                commands.append(self._link(reads, out, 'long reads'))
            else:
                size = parse_size(params.get('genome_size'))
                argv = [tool('filtlong'),
                        '--min_length', str(params.get('long_min_len') or 0),
                        '--length_weight', str(params.get('length_weight') or 10)]
                if params.get('long_cov'):
                    argv += ['--target_bases', str(int(size * int(params['long_cov'])))]
                # filtlong reads its input twice, so it cannot take a pipe: it
                # needs a real file. It also aborts under non en_US locales,
                # hence LC_ALL=C. Several files are merged into a temporary one.
                source = reads[0]
                if len(reads) > 1:
                    source = os.path.join(out_dir, 'long.merged.tmp.fastq.gz')
                    commands.append(Command(
                        shell='cat %s > %s' % (joined, q(source)),
                        label='Concatenate %d long-read files' % len(reads)))
                commands.append(Command(
                    shell='LC_ALL=C LANG=C %s %s | %s -p %d > %s.tmp && mv %s.tmp %s'
                          % (' '.join(q(a) for a in argv), q(source), q(tool('pigz')),
                             min(threads, 32), q(out), q(out), q(out)),
                    label='Keep the longest long reads (filtlong)'))
                if len(reads) > 1:
                    commands.append(Command(shell='rm -f %s' % q(source),
                                            label='Remove the temporary merge'))
            commands.append(Command(
                argv=[tool('seqkit'), 'stats', '-a', '-j', str(min(threads, 8)), out],
                label='Long reads after sampling'))

        if proj.has_short and proj.short_type != 'sanger':
            r1, r2 = (proj.data['short_reads'].get('r1'),
                      proj.data['short_reads'].get('r2'))
            o1, o2 = sampled_short_paths(proj)
            if not sample:
                commands.append(self._link([r1], o1, 'short reads (R1)'))
                if proj.is_paired and r2:
                    commands.append(self._link([r2], o2, 'short reads (R2)'))
            else:
                argv = [tool('rasusa'), 'reads',
                        '--coverage', str(params.get('short_cov')),
                        '--genome-size', str(parse_size(params.get('genome_size'))),
                        '--seed', str(params.get('seed') if params.get('seed') is not None else 11),
                        '-o', o1]
                if proj.is_paired and r2:
                    argv += ['-o', o2]
                argv += [r1] + ([r2] if proj.is_paired and r2 else [])
                commands.append(Command(argv=argv, label='Random subsample (rasusa)'))
            files = [o1] + ([o2] if proj.is_paired and r2 else [])
            commands.append(Command(
                argv=[tool('seqkit'), 'stats', '-a', '-j', str(min(threads, 8))] + files,
                label='Short reads after sampling'))
        return commands

    @staticmethod
    def _link(sources, dest, what):
        """Point ``dest`` at the original file(s) without copying a single-file input."""
        q = shlex.quote
        if len(sources) == 1 and sources[0].endswith('.gz'):
            return Command(shell='ln -sfn %s %s' % (q(sources[0]), q(dest)),
                           label='Link %s (no sampling)' % what)
        joined = ' '.join(q(s) for s in sources)
        cat = 'cat %s' % joined
        if not all(s.endswith('.gz') for s in sources):
            cat = '(%s)' % '; '.join(
                ('pigz -dc %s' if s.endswith('.gz') else 'cat %s') % q(s) for s in sources)
            return Command(shell='%s | %s -c > %s' % (cat, q(tool('pigz')), q(dest)),
                           label='Combine and compress %s (no sampling)' % what)
        return Command(shell='%s > %s' % (cat, q(dest)),
                       label='Combine %s (no sampling)' % what)

    def outputs(self, proj):
        d = os.path.join(proj.path, 'sampled')
        if not os.path.isdir(d):
            return []
        return [os.path.join(d, n) for n in sorted(os.listdir(d))]


# --- 1. Long-read QC ----------------------------------------------------------

class ReadQcStep(Step):
    id = 'read_qc'
    title = 'Read QC'
    tool_name = 'FastQC'
    icon = 'fa-solid fa-chart-column'
    description = ('Per-base quality, length distribution, adapter content, '
                   'duplication and overrepresented sequences for every read set '
                   'in the project. FastQC is the module MultiQC is built around, '
                   'so these results are what the aggregated report at the end of '
                   'the pipeline displays.')

    def applies(self, proj):
        return proj.has_long or proj.has_short

    def validate(self, proj, params, ctx=None):
        if not os.path.exists(tool('fastqc')):
            return ['FastQC is not installed in %s.' % tool('fastqc')]
        return []

    def options(self, proj):
        opts = [
            threads_opt(default=8,
                        help='FastQC parallelises across files, not within one, '
                             'so more threads than input files does not help.'),
            Opt('nogroup', 'Ungrouped base positions', 'bool', default=False,
                help='Show every base position instead of grouping them past 50 bp '
                     '(--nogroup). Much more detail, and much larger reports on '
                     'long reads.'),
            Opt('min_length', 'Minimum length for the plots', 'int', advanced=True,
                help='Artificial lower length limit, so short and long libraries '
                     'can share a plot scale (--min_length).'),
            Opt('kmers', 'K-mer length', 'int', default=7, min=2, max=10, advanced=True,
                help='K-mer size used for the over-representation module (-k).'),
            Opt('svg', 'SVG graphs', 'bool', default=False, advanced=True,
                help='Save the figures as SVG instead of PNG (--svg).'),
            Opt('memory', 'Java heap per file', 'int', default=512, unit='MB', advanced=True,
                help='Base memory FastQC allocates per file (--memory). Raise it '
                     'if very long reads cause it to run out of memory.'),
        ]
        if proj.has_long:
            opts.append(Opt(
                'seqkit_summary', 'Also compute assembly-oriented statistics', 'bool',
                default=True,
                help='Runs seqkit stats on the long reads, concurrently with '
                     'FastQC, to get read N50 and total yield, which FastQC does '
                     'not report but which decide whether coverage is sufficient '
                     'for the declared genome size. Shown as a table on the '
                     'report page. Short reads are skipped: their N50 is just the '
                     'read length, and FastQC already reports read count.'))
        return opts

    def build(self, proj, params, ctx=None):
        reports = os.path.join(proj.path, 'reports')
        out_dir = os.path.join(reports, 'fastqc')
        os.makedirs(out_dir, exist_ok=True)
        q = shlex.quote

        long_targets = list(current_long_reads(proj, ctx))
        r1, r2 = current_short_reads(proj, ctx)
        targets = long_targets + [f for f in (r1, r2) if f]
        if not targets:
            raise ValueError('no read files are assigned to this project')

        argv = [tool('fastqc'), '--outdir', out_dir, '--extract', '--quiet',
                '--threads', str(min(proj.resolve_threads(params), len(targets))),
                '--memory', str(params.get('memory') or 512),
                '--kmers', str(params.get('kmers') or 7)]
        if params.get('nogroup'):
            argv.append('--nogroup')
        if params.get('min_length'):
            argv += ['--min_length', str(params['min_length'])]
        if params.get('svg'):
            argv.append('--svg')
        argv += targets

        if not (long_targets and params.get('seqkit_summary', True)):
            return [Command(argv=argv, label='FastQC')]

        # FastQC has no notion of N50 or total yield, which are exactly the
        # numbers that decide whether long-read coverage is enough for the
        # declared genome size. seqkit fills that gap; MultiQC cannot read it,
        # so it is surfaced on the report page instead. Short reads are left
        # out: on fixed-length Illumina reads N50 is the read length, and a
        # second full decompression of a deep run costs hours (a 2 x 76 GB
        # library spent 5.5 h in FastQC and was still in seqkit 8 h later).
        #
        # Both tools are bound by single-threaded gzip decompression of the
        # same files, so they run side by side rather than one after the other.
        stats = os.path.join(reports, 'read_stats.tsv')
        seqkit = [tool('seqkit'), 'stats', '--quiet', '-T', '-a',
                  '-j', str(min(proj.resolve_threads(params), len(long_targets)))]
        seqkit_line = '%s > %s' % (' '.join(q(a) for a in seqkit + long_targets),
                                   q(stats))
        fastqc_line = ' '.join(q(a) for a in argv)
        return [
            Command(shell=(
                '%s & fastqc_pid=$!; %s; seqkit_rc=$?; '
                'wait $fastqc_pid; fastqc_rc=$?; '
                'if [ $fastqc_rc -ne 0 ]; then (exit $fastqc_rc); '
                'else (exit $seqkit_rc); fi' % (fastqc_line, seqkit_line)),
                label='FastQC + seqkit stats on long reads (concurrent)'),
            Command(shell='column -t %s' % q(stats), label='Summary'),
        ]

    def outputs(self, proj):
        found = []
        out_dir = os.path.join(proj.path, 'reports', 'fastqc')
        if os.path.isdir(out_dir):
            found += [os.path.join(out_dir, n) for n in sorted(os.listdir(out_dir))
                      if n.endswith('.html')]
        stats = os.path.join(proj.path, 'reports', 'read_stats.tsv')
        if os.path.exists(stats):
            found.append(stats)
        return found


# --- 2. Long-read cleaning ----------------------------------------------------

class CleanLongStep(Step):
    id = 'clean_long'
    title = 'Long-read cleaning'
    tool_name = 'fastplong'
    icon = 'fa-solid fa-broom'
    description = ('Length and quality filtering plus adapter trimming for long '
                   'reads. Skipped by default for HiFi and pre-corrected reads, '
                   'where it removes more signal than noise.')

    def applies(self, proj):
        return proj.has_long and proj.long_spec.get('needs_qc', False)

    def options(self, proj):
        return [
            threads_opt(max=16, warn='fastplong saturates at 16 threads; higher values do not help.'),
            Opt('length_required', 'Minimum read length', 'int', default=1000, unit='bp',
                help='Reads shorter than this are discarded (-l). Tool default is 15; 1000 is the value used in the H. majoris scripts.'),
            Opt('mean_qual', 'Minimum mean quality', 'int', default=10,
                help='Discard reads whose mean Phred score is below this (-m). 0 disables the check.'),
            Opt('length_limit', 'Maximum read length', 'int', default=0, advanced=True,
                help='Discard reads longer than this (--length_limit). 0 means no limit.'),
            Opt('qualified_quality_phred', 'Qualified base quality', 'int', default=15, advanced=True,
                help='A base counts as qualified at or above this Phred score (-q).'),
            Opt('unqualified_percent_limit', 'Max unqualified bases', 'int', default=40, unit='%', advanced=True,
                help='Discard the read if more than this percentage of bases are unqualified (-u).'),
            Opt('n_base_limit', 'Max N bases', 'int', default=5, advanced=True,
                help='Discard reads carrying more than this many N bases (-n).'),
            Opt('disable_adapter_trimming', 'Disable adapter trimming', 'bool', default=False, advanced=True,
                help='Adapter trimming is on by default and auto-detects the sequences (-A disables it).'),
            Opt('adapter_fasta', 'Adapter FASTA', 'text', default='', advanced=True,
                help='Trim against every sequence in this FASTA instead of the auto-detected adapters (-a).'),
            Opt('trim_front', 'Trim from 5\' end', 'int', default=0, unit='bp', advanced=True, help='Cut this many bases from the read start (-f).'),
            Opt('trim_tail', 'Trim from 3\' end', 'int', default=0, unit='bp', advanced=True, help='Cut this many bases from the read end (-t).'),
            Opt('trim_poly_x', 'Trim polyX tails', 'bool', default=False, advanced=True, help='Enable polyX trimming at the 3\' end (-x).'),
            Opt('low_complexity_filter', 'Low-complexity filter', 'bool', default=False, advanced=True, help='Drop low-complexity reads (-y).'),
            Opt('complexity_threshold', 'Complexity threshold', 'int', default=30, unit='%', advanced=True, help='Required complexity when the filter is on (-Y).'),
            Opt('compression', 'Gzip level', 'int', default=4, min=1, max=9, advanced=True, help='Output compression level, 1 fastest to 9 smallest (-z).'),
        ]

    def build(self, proj, params, ctx=None):
        reads = current_long_reads(proj, ctx)
        out = os.path.join(proj.path, 'clean', 'long.clean.fastq.gz')
        html = os.path.join(proj.path, 'reports', 'fastplong.html')
        json_report = os.path.join(proj.path, 'reports', 'fastplong.json')
        os.makedirs(os.path.dirname(out), exist_ok=True)
        os.makedirs(os.path.dirname(html), exist_ok=True)

        commands = []
        source = reads[0]
        # fastplong takes a single input; concatenate first when several files
        # were registered for the same library.
        if len(reads) > 1:
            merged = os.path.join(proj.path, 'clean', 'long.merged.fastq.gz')
            joined = ' '.join(shlex.quote(r) for r in reads)
            commands.append(Command(
                shell='cat %s > %s' % (joined, shlex.quote(merged)),
                label='Concatenate %d long-read files' % len(reads)))
            source = merged

        argv = [tool('fastplong'), '--in', source, '--out', out,
                '--html', html, '--json', json_report,
                '--thread', str(min(proj.resolve_threads(params), 16))]
        argv += ['--length_required', str(params.get('length_required', 1000))]
        argv += ['--mean_qual', str(params.get('mean_qual', 10))]
        if params.get('length_limit'):
            argv += ['--length_limit', str(params['length_limit'])]
        argv += ['--qualified_quality_phred', str(params.get('qualified_quality_phred', 15))]
        argv += ['--unqualified_percent_limit', str(params.get('unqualified_percent_limit', 40))]
        argv += ['--n_base_limit', str(params.get('n_base_limit', 5))]
        if params.get('disable_adapter_trimming'):
            argv.append('--disable_adapter_trimming')
        if params.get('adapter_fasta'):
            argv += ['--adapter_fasta', str(params['adapter_fasta'])]
        if params.get('trim_front'):
            argv += ['--trim_front', str(params['trim_front'])]
        if params.get('trim_tail'):
            argv += ['--trim_tail', str(params['trim_tail'])]
        if params.get('trim_poly_x'):
            argv.append('--trim_poly_x')
        if params.get('low_complexity_filter'):
            argv += ['--low_complexity_filter',
                     '--complexity_threshold', str(params.get('complexity_threshold', 30))]
        argv += ['--compression', str(params.get('compression', 4))]
        commands.append(Command(argv=argv, label='fastplong'))
        return commands

    def outputs(self, proj):
        html = os.path.join(proj.path, 'reports', 'fastplong.html')
        return [html] if os.path.exists(html) else []


# --- 3. Short-read cleaning ---------------------------------------------------

class CleanShortStep(Step):
    id = 'clean_short'
    title = 'Short-read cleaning'
    tool_name = 'fastp'
    icon = 'fa-solid fa-broom'
    description = ('Adapter trimming, quality filtering and per-base quality '
                   'reporting for the short-read library.')

    def applies(self, proj):
        return proj.has_short and proj.short_type != 'sanger'

    def options(self, proj):
        opts = [
            threads_opt(max=16, warn='fastp saturates at 16 threads; higher values do not help.'),
            Opt('length_required', 'Minimum read length', 'int', default=15, unit='bp',
                help='Reads shorter than this are discarded (-l).'),
            Opt('qualified_quality_phred', 'Qualified base quality', 'int', default=15,
                help='A base counts as qualified at or above this Phred score (-q).'),
            Opt('unqualified_percent_limit', 'Max unqualified bases', 'int', default=40, unit='%',
                help='Discard the read if more than this percentage of bases are unqualified (-u).'),
            Opt('n_base_limit', 'Max N bases', 'int', default=5, advanced=True, help='Discard reads with more than this many N bases (-n).'),
            Opt('disable_adapter_trimming', 'Disable adapter trimming', 'bool', default=False, advanced=True,
                help='Adapter trimming is on by default (-A disables it).'),
            Opt('detect_adapter_for_pe', 'Auto-detect PE adapters', 'bool', default=True, advanced=True,
                help='Detect adapters for paired-end data by overlap analysis (--detect_adapter_for_pe).'),
            Opt('cut_front', 'Trim 5\' by sliding window', 'bool', default=False, advanced=True, help='Sliding window from the 5\' end, dropping low-quality bases (-5).'),
            Opt('cut_tail', 'Trim 3\' by sliding window', 'bool', default=False, advanced=True, help='Sliding window from the 3\' end, dropping low-quality bases (-3).'),
            Opt('cut_mean_quality', 'Sliding window quality', 'int', default=20, advanced=True, help='Mean quality required inside the sliding window (-M).'),
            Opt('cut_window_size', 'Sliding window size', 'int', default=4, advanced=True, help='Window size for the trimming options above (-W).'),
            Opt('trim_poly_g', 'Trim polyG', 'bool', default=False, advanced=True,
                help='PolyG trimming, relevant for NovaSeq/NextSeq two-colour chemistry (-g).'),
            Opt('dedup', 'Deduplicate', 'bool', default=False, advanced=True, help='Drop duplicated reads/pairs (--dedup).'),
            Opt('compression', 'Gzip level', 'int', default=4, min=1, max=9, advanced=True, help='Output compression level (-z).'),
        ]
        if proj.is_paired:
            opts.insert(5, Opt('correction', 'Overlap-based correction', 'bool', default=False, advanced=True,
                               help='Correct mismatched bases in the overlapped region of a pair (-c).'))
        return opts

    def build(self, proj, params, ctx=None):
        r1, r2 = current_short_reads(proj, ctx)
        clean_dir = os.path.join(proj.path, 'clean')
        os.makedirs(clean_dir, exist_ok=True)
        html = os.path.join(proj.path, 'reports', 'fastp.html')
        json_report = os.path.join(proj.path, 'reports', 'fastp.json')
        os.makedirs(os.path.dirname(html), exist_ok=True)

        argv = [tool('fastp'), '--in1', r1]
        if proj.is_paired and r2:
            argv += ['--in2', r2,
                     '--out1', os.path.join(clean_dir, 'short_1.clean.fastq.gz'),
                     '--out2', os.path.join(clean_dir, 'short_2.clean.fastq.gz')]
        else:
            argv += ['--out1', os.path.join(clean_dir, 'short.clean.fastq.gz')]
        argv += ['--html', html, '--json', json_report,
                 '--thread', str(min(proj.resolve_threads(params), 16))]
        argv += ['--length_required', str(params.get('length_required', 15))]
        argv += ['--qualified_quality_phred', str(params.get('qualified_quality_phred', 15))]
        argv += ['--unqualified_percent_limit', str(params.get('unqualified_percent_limit', 40))]
        argv += ['--n_base_limit', str(params.get('n_base_limit', 5))]
        if params.get('disable_adapter_trimming'):
            argv.append('--disable_adapter_trimming')
        elif proj.is_paired and params.get('detect_adapter_for_pe', True):
            argv.append('--detect_adapter_for_pe')
        if params.get('correction'):
            argv.append('--correction')
        if params.get('cut_front'):
            argv.append('--cut_front')
        if params.get('cut_tail'):
            argv.append('--cut_tail')
        if params.get('cut_front') or params.get('cut_tail'):
            argv += ['--cut_mean_quality', str(params.get('cut_mean_quality', 20)),
                     '--cut_window_size', str(params.get('cut_window_size', 4))]
        if params.get('trim_poly_g'):
            argv.append('--trim_poly_g')
        if params.get('dedup'):
            argv.append('--dedup')
        argv += ['--compression', str(params.get('compression', 4))]
        return [Command(argv=argv, label='fastp')]

    def outputs(self, proj):
        html = os.path.join(proj.path, 'reports', 'fastp.html')
        return [html] if os.path.exists(html) else []


# --- 4. Host removal, long reads ---------------------------------------------

class HostRemoveLongStep(Step):
    id = 'host_long'
    title = 'Host removal — long reads'
    tool_name = 'minimap2 + samtools'
    icon = 'fa-solid fa-filter'
    description = ('Maps the long reads against the host genome and keeps only '
                   'the reads that do not align, which are the putative parasite '
                   'reads. The host index is built once and cached in the shared '
                   'host library.')

    def applies(self, proj):
        return proj.has_long and proj.has_host

    def validate(self, proj, params, ctx=None):
        return [e for e in (check_subcommand('samtools', 'fastq'),) if e]

    def options(self, proj):
        preset = proj.long_spec.get('minimap2', 'map-ont')
        return [
            threads_opt(),
            Opt('preset', 'minimap2 preset', 'choice', default=preset,
                choices=[('map-ont', 'map-ont — Nanopore vs reference'),
                         ('map-pb', 'map-pb — PacBio CLR vs reference'),
                         ('map-hifi', 'map-hifi — PacBio HiFi vs reference'),
                         ('map-iclr', 'map-iclr — ICLR vs reference'),
                         ('lr:hq', 'lr:hq — accurate long reads (<1% error)')],
                help='Alignment preset (-x). Pre-selected from the declared read type.'),
            Opt('keep_bam', 'Keep the alignment BAM', 'bool', default=False, advanced=True,
                help='By default only the unmapped reads are kept and the alignment is discarded, which saves a lot of disk.'),
            Opt('secondary', 'Report secondary alignments', 'bool', default=False, advanced=True,
                help='Turning this off (--secondary=no) makes filtering faster and is normally what you want here.'),
            Opt('sort_threads', 'samtools threads', 'int', default=4, advanced=True,
                help='Threads for the samtools stages of the pipe (-@).'),
        ]

    def build(self, proj, params, ctx=None):
        host = proj.data['host']
        threads = proj.resolve_threads(params)
        sort_threads = int(params.get('sort_threads') or 4)
        mmi = host_minimap2_index(host)
        out = os.path.join(proj.path, 'hostfree', 'long.parasite.fastq.gz')
        stats = os.path.join(proj.path, 'reports', 'host_long.flagstat.txt')
        os.makedirs(os.path.dirname(out), exist_ok=True)
        os.makedirs(os.path.dirname(stats), exist_ok=True)

        commands = []
        if not host_minimap2_ready(host):
            commands += build_minimap2_index_commands(
                host, threads, params.get('preset') or 'map-ont')

        reads = current_long_reads(proj, ctx)
        bam = os.path.join(proj.path, 'hostfree', 'long.host.bam')
        q = shlex.quote
        samtools = q(tool('samtools'))

        mm2 = '%s -ax %s -t %d' % (q(tool('minimap2')),
                                   params.get('preset') or 'map-ont', threads)
        if not params.get('secondary'):
            mm2 += ' --secondary=no'
        mm2 += ' %s %s' % (q(mmi), ' '.join(q(r) for r in reads))

        if params.get('keep_bam'):
            commands.append(Command(
                shell='%s | %s view -b -@ %d - > %s'
                      % (mm2, samtools, sort_threads, q(bam)),
                label='Map long reads to host'))
            commands.append(Command(
                shell='%s flagstat -@ %d %s > %s'
                      % (samtools, sort_threads, q(bam), q(stats)),
                label='Host mapping rate'))
            commands.append(Command(
                shell='%s view -b -f 4 -@ %d %s | %s fastq - | gzip -c > %s'
                      % (samtools, sort_threads, q(bam), samtools, q(out)),
                label='Extract unmapped (parasite) reads'))
        else:
            # Single pass, nothing large touches the disk: tee the alignment
            # stream so flagstat can count host reads while the main branch
            # keeps the unmapped ones. Writing the full BAM for a deep long-read
            # library against a gigabase host genome would cost hundreds of GB
            # for a file we discard immediately afterwards.
            commands.append(Command(
                shell='%s | tee >(%s flagstat -@ %d - > %s) '
                      '| %s view -b -f 4 -@ %d - | %s fastq - | gzip -c > %s'
                      % (mm2, samtools, sort_threads, q(stats),
                         samtools, sort_threads, samtools, q(out)),
                label='Map to host and keep unmapped (parasite) reads'))
        commands.append(Command(shell='cat %s' % q(stats),
                                label='Host mapping summary'))
        return commands

    def outputs(self, proj):
        out = os.path.join(proj.path, 'hostfree', 'long.parasite.fastq.gz')
        return [out] if os.path.exists(out) else []


# --- 5. Host removal, short reads --------------------------------------------

class HostRemoveShortStep(Step):
    id = 'host_short'
    title = 'Host removal — short reads'
    tool_name = 'bowtie2'
    icon = 'fa-solid fa-filter'
    description = ('Maps the short reads against the host genome and keeps the '
                   'unaligned pairs. The bowtie2 index is built once and cached '
                   'in the shared host library.')

    def applies(self, proj):
        return proj.has_short and proj.has_host and proj.short_type != 'sanger'

    def validate(self, proj, params, ctx=None):
        if proj.has_host and host_index_in_progress(proj.data['host']):
            return ['A bowtie2 index for %s is still being built. Wait for that '
                    'job to finish -- starting this step now would delete its '
                    'temporary files and both builds would fail.'
                    % proj.data['host'].get('label', 'this host')]
        return []

    def options(self, proj):
        return [
            threads_opt(),
            Opt('preset', 'Sensitivity preset', 'choice', default='sensitive',
                choices=[('very-fast', 'very-fast'), ('fast', 'fast'),
                         ('sensitive', 'sensitive (bowtie2 default)'),
                         ('very-sensitive', 'very-sensitive')],
                help='Speed/sensitivity trade-off. More sensitive settings remove more host reads at the cost of runtime.'),
            Opt('mode', 'Alignment mode', 'choice', default='end-to-end',
                choices=[('end-to-end', 'end-to-end (default)'), ('local', 'local (soft-clipping allowed)')],
                help='end-to-end requires the whole read to align; local allows soft-clipped ends.'),
            Opt('maxins', 'Maximum fragment length', 'int', default=500, advanced=True,
                help='Maximum insert size for a valid paired-end alignment (-X).'),
            Opt('index_threads', 'Index-building threads', 'int', default=None, advanced=True,
                help='Threads for bowtie2-build, only used the first time a host genome is indexed.'),
        ]

    def build(self, proj, params, ctx=None):
        host = proj.data['host']
        threads = proj.resolve_threads(params)
        prefix = host_bowtie2_prefix(host)
        r1, r2 = current_short_reads(proj, ctx)
        out_dir = os.path.join(proj.path, 'hostfree')
        os.makedirs(out_dir, exist_ok=True)
        stats = os.path.join(proj.path, 'reports', 'host_short.bowtie2.txt')
        os.makedirs(os.path.dirname(stats), exist_ok=True)

        commands = []
        if not host_bowtie2_ready(host):
            commands += build_bowtie2_index_commands(
                host, params.get('index_threads') or threads)

        argv = [tool('bowtie2'), '-x', prefix,
                '--%s' % (params.get('preset') or 'sensitive'),
                '--threads', str(threads)]
        if (params.get('mode') or 'end-to-end') == 'local':
            argv.append('--local')
        if proj.is_paired and r2:
            argv += ['-1', r1, '-2', r2,
                     '--un-conc-gz', os.path.join(out_dir, 'short.parasite_%.fq.gz'),
                     '-X', str(params.get('maxins', 500))]
        else:
            argv += ['-U', r1, '--un-gz', os.path.join(out_dir, 'short.parasite.fq.gz')]
        argv += ['-S', '/dev/null']

        # bowtie2 writes its alignment summary to stderr; the runner captures it
        # into the step log, and we also keep a standalone copy for the report.
        q = shlex.quote
        line = ' '.join(q(a) for a in argv) + ' 2> %s' % q(stats)
        commands.append(Command(shell=line, label='Map short reads to host'))
        commands.append(Command(shell='cat %s' % q(stats),
                                label='Host mapping summary'))
        return commands

    def outputs(self, proj):
        found = []
        for name in ('short.parasite_1.fq.gz', 'short.parasite_2.fq.gz',
                     'short.parasite.fq.gz'):
            p = os.path.join(proj.path, 'hostfree', name)
            if os.path.exists(p):
                found.append(p)
        return found


# --- 6. Long-read assembly ----------------------------------------------------

class AssembleFlyeStep(Step):
    id = 'assemble_flye'
    title = 'Long-read assembly'
    tool_name = 'Flye'
    icon = 'fa-solid fa-puzzle-piece'
    description = ('De novo assembly from the long reads. The assembly mode is '
                   'pre-selected from the declared read type, and Flye runs its '
                   'own long-read polishing iterations internally.')

    def applies(self, proj):
        return proj.has_long

    def options(self, proj):
        mode = proj.long_spec.get('flye', '--nano-raw')
        return [
            threads_opt(help='Flye scales well up to all 32 cores.'),
            Opt('mode', 'Assembly mode', 'choice', default=mode,
                choices=[(v['flye'], v['label']) for v in LONG_READ_TYPES.values()],
                help='Read type passed to Flye. Pre-selected from the project declaration; change it only if the declaration was wrong.'),
            Opt('genome_size', 'Estimated genome size', 'text', default=proj.data.get('genome_size', '30m'),
                placeholder='e.g. 30m, 2.6g',
                help='Estimated genome size (-g). Haemosporidian genomes run about 25-30 Mb.'),
            Opt('iterations', 'Polishing iterations', 'int', default=2, min=0, max=10,
                help='Rounds of Flye\'s internal long-read polisher (-i). The Galaxy workflow uses 2.'),
            Opt('meta', 'Metagenome mode', 'bool', default=False,
                help='For uneven coverage or mixed communities (--meta).'),
            Opt('scaffold', 'Enable scaffolding', 'bool', default=False, advanced=True,
                help='Scaffold contigs using the assembly graph (--scaffold). Disabled by default.'),
            Opt('keep_haplotypes', 'Keep haplotypes', 'bool', default=False, advanced=True,
                help='Do not collapse alternative haplotypes (--keep-haplotypes).'),
            Opt('no_alt_contigs', 'Drop alternative contigs', 'bool', default=False, advanced=True,
                help='Do not output contigs representing alternative haplotypes (--no-alt-contigs).'),
            Opt('min_overlap', 'Minimum read overlap', 'int', advanced=True,
                help='Minimum overlap between reads (-m). Empty means auto.'),
            Opt('asm_coverage', 'Reduced coverage for disjointigs', 'int', advanced=True,
                help='Use only this much coverage for the initial disjointig assembly (--asm-coverage). Useful on very deep datasets.'),
            Opt('read_error', 'Read error rate', 'float', advanced=True,
                help='Override the expected error rate as a fraction, e.g. 0.03 (--read-error).'),
            Opt('resume', 'Resume from last stage', 'bool', default=False, advanced=True,
                help='Continue a previous Flye run in the same output directory (--resume).'),
            Opt('extra_params', 'Extra parameters', 'text', default='', advanced=True,
                placeholder='comma-separated', help='Passed straight through to --extra-params.'),
        ]

    def validate(self, proj, params, ctx=None):
        errors = []
        if not current_long_reads(proj, ctx):
            errors.append('No long-read files are registered for this project.')
        size = (params.get('genome_size') or '').strip().lower()
        if size and not size.rstrip('kmg').replace('.', '', 1).isdigit():
            errors.append('Genome size must look like 30m, 2.6g or a plain number of bases.')
        return errors

    def build(self, proj, params, ctx=None):
        out_dir = os.path.join(proj.path, 'assembly', 'flye')
        os.makedirs(out_dir, exist_ok=True)
        argv = [tool('flye'), params.get('mode') or '--nano-raw']
        argv += current_long_reads(proj, ctx)
        argv += ['--out-dir', out_dir,
                 '--threads', str(proj.resolve_threads(params)),
                 '--iterations', str(params.get('iterations', 2))]
        if params.get('genome_size'):
            argv += ['--genome-size', str(params['genome_size'])]
        if params.get('meta'):
            argv.append('--meta')
        if params.get('scaffold'):
            argv.append('--scaffold')
        if params.get('keep_haplotypes'):
            argv.append('--keep-haplotypes')
        if params.get('no_alt_contigs'):
            argv.append('--no-alt-contigs')
        if params.get('min_overlap'):
            argv += ['--min-overlap', str(params['min_overlap'])]
        if params.get('asm_coverage'):
            argv += ['--asm-coverage', str(params['asm_coverage'])]
        if params.get('read_error'):
            argv += ['--read-error', str(params['read_error'])]
        if params.get('resume'):
            argv.append('--resume')
        if params.get('extra_params'):
            argv += ['--extra-params', str(params['extra_params'])]
        return [Command(argv=argv, label='Flye')]

    def outputs(self, proj):
        found = []
        for name in ('assembly.fasta', 'assembly_info.txt', 'assembly_graph.gfa'):
            p = os.path.join(proj.path, 'assembly', 'flye', name)
            if os.path.exists(p):
                found.append(p)
        return found


# --- 7. Short-read polishing --------------------------------------------------

class PolishPilonStep(Step):
    id = 'polish_pilon'
    title = 'Short-read polishing'
    tool_name = 'bwa-mem2 + pilon'
    icon = 'fa-solid fa-wand-magic-sparkles'
    description = ('Iterative polishing of the long-read assembly with the '
                   'high-accuracy short reads. Each round maps the reads to the '
                   'current assembly and feeds the alignment to pilon, then the '
                   'output becomes the input of the next round.')

    def applies(self, proj):
        return proj.has_long and proj.has_short and proj.short_type != 'sanger'

    def options(self, proj):
        recommended = proj.long_spec.get('polish_recommended', True)
        warn = ''
        if not recommended:
            warn = ('The declared read type is already high accuracy, so '
                    'short-read polishing usually changes very little and can '
                    'introduce errors in repetitive regions.')
        return [
            Opt('rounds', 'Polishing rounds', 'int', default=3, min=1, max=6,
                help='Number of map + pilon iterations. The Galaxy workflow uses 3; the shell scripts used 2.',
                warn=warn),
            Opt('aligner', 'Aligner', 'choice', default='bwa-mem2',
                choices=[('bwa-mem2', 'bwa-mem2 (used by the Galaxy workflow)'),
                         ('bwa', 'bwa mem (used by the shell scripts)'),
                         ('bowtie2', 'bowtie2')],
                help='Aligner used to map the short reads onto the assembly each round.'),
            threads_opt(help='Threads for the alignment and sorting stages.'),
            Opt('java_heap', 'Java heap size', 'text', default='80g', advanced=True,
                help='Maximum JVM heap for pilon (-Xmx). Pilon is memory hungry on large assemblies.',
                warn='pilon 1.24 removed --threads and ignores it, so heap size is the knob that matters here.'),
            Opt('fix', 'Issues to fix', 'multichoice', default=['all'],
                choices=[('snps', 'snps — individual base errors'),
                         ('indels', 'indels — small insertions and deletions'),
                         ('gaps', 'gaps — fill gaps'),
                         ('local', 'local — detect and fix local misassemblies'),
                         ('all', 'all — everything above (default)'),
                         ('bases', 'bases — shorthand for snps + indels'),
                         ('none', 'none — call variants without writing a new FASTA')],
                help='Categories of issue pilon will try to fix (--fix).'),
            Opt('changes', 'Write changes file', 'bool', default=True,
                help='List every change made to the assembly (--changes). Useful to see polishing converge across rounds.'),
            Opt('vcf', 'Write VCF', 'bool', default=False, advanced=True, help='Emit a VCF of the called variants (--vcf).'),
            Opt('tracks', 'Write browser tracks', 'bool', default=False, advanced=True, help='Emit BED/WIG tracks for genome browsers (--tracks).'),
            Opt('diploid', 'Diploid sample', 'bool', default=False, advanced=True, help='Affects heterozygous SNP calling (--diploid).'),
            Opt('mindepth', 'Minimum depth', 'text', default='', advanced=True, placeholder='0.1',
                help='Depth required to call a variant (--mindepth); a fraction below 1 is relative to mean coverage.'),
            Opt('minmq', 'Minimum mapping quality', 'int', advanced=True, help='Minimum MAPQ for a read to count in pileups (--minmq).'),
            Opt('minqual', 'Minimum base quality', 'int', advanced=True, help='Minimum base quality to consider in pileups (--minqual).'),
            Opt('chunksize', 'Chunk size', 'int', default=10000000, advanced=True,
                help='FASTA elements larger than this are processed in pieces (--chunksize).'),
            Opt('sort_memory', 'samtools sort memory per thread', 'text', default='2G', advanced=True,
                help='Memory per sorting thread (samtools sort -m).'),
        ]

    def validate(self, proj, params, ctx=None):
        errors = [e for e in (check_subcommand('samtools', 'sort'),) if e]
        fix = params.get('fix') or ['all']
        if isinstance(fix, str):
            fix = [fix]
        if 'none' in fix and len(fix) > 1:
            errors.append('pilon --fix "none" cannot be combined with other categories.')
        if 'all' in fix and len(fix) > 1:
            errors.append('pilon --fix "all" already includes the other categories; select it alone.')
        return errors

    def build(self, proj, params, ctx=None):
        threads = proj.resolve_threads(params)
        rounds = int(params.get('rounds', 3))
        aligner = params.get('aligner') or 'bwa-mem2'
        r1, r2 = current_short_reads(proj, ctx)
        sort_mem = params.get('sort_memory') or '2G'
        q = shlex.quote

        fix = params.get('fix') or ['all']
        if isinstance(fix, str):
            fix = [fix]

        commands = []
        current = flye_assembly(proj)

        for i in range(1, rounds + 1):
            out_dir = os.path.join(proj.path, 'polish', 'pilon_round_%d' % i)
            prefix = 'pilon_round_%d' % i
            bam = os.path.join(out_dir, 'aligned.sorted.bam')
            os.makedirs(out_dir, exist_ok=True)

            commands.append(Command(shell='mkdir -p %s' % q(out_dir),
                                    label='Round %d: prepare' % i))

            if aligner == 'bowtie2':
                idx = os.path.join(out_dir, 'ref')
                commands.append(Command(
                    argv=[tool('bowtie2-build'), '--threads', str(threads), current, idx],
                    label='Round %d: index assembly' % i))
                align = '%s -x %s --threads %d' % (q(tool('bowtie2')), q(idx), threads)
                align += (' -1 %s -2 %s' % (q(r1), q(r2))) if r2 else (' -U %s' % q(r1))
            else:
                binary = tool('bwa-mem2') if aligner == 'bwa-mem2' else tool('bwa')
                commands.append(Command(argv=[binary, 'index', current],
                                        label='Round %d: index assembly' % i))
                align = '%s mem -t %d %s %s' % (q(binary), threads, q(current), q(r1))
                if r2:
                    align += ' %s' % q(r2)

            commands.append(Command(
                shell='%s | %s sort -@ %d -m %s -o %s -'
                      % (align, q(tool('samtools')), threads, q(sort_mem), q(bam)),
                label='Round %d: map and sort short reads' % i))
            commands.append(Command(
                argv=[tool('samtools'), 'index', '-@', str(threads), bam],
                label='Round %d: index BAM' % i))

            bam_flag = proj.short_spec.get('pilon_bam') or '--frags'
            pilon_argv = [tool('pilon'), '-Xmx%s' % (params.get('java_heap') or '80g'),
                          '--genome', current, bam_flag, bam,
                          '--output', prefix, '--outdir', out_dir,
                          '--fix', ','.join(fix)]
            if params.get('changes'):
                pilon_argv.append('--changes')
            if params.get('vcf'):
                pilon_argv.append('--vcf')
            if params.get('tracks'):
                pilon_argv.append('--tracks')
            if params.get('diploid'):
                pilon_argv.append('--diploid')
            if params.get('mindepth'):
                pilon_argv += ['--mindepth', str(params['mindepth'])]
            if params.get('minmq') not in (None, ''):
                pilon_argv += ['--minmq', str(params['minmq'])]
            if params.get('minqual') not in (None, ''):
                pilon_argv += ['--minqual', str(params['minqual'])]
            if params.get('chunksize'):
                pilon_argv += ['--chunksize', str(params['chunksize'])]
            commands.append(Command(argv=pilon_argv, label='Round %d: pilon' % i))

            # Drop the round's BAM once pilon is done; three rounds of alignments
            # against a 30 Mb assembly with 50 GB of reads adds up fast.
            commands.append(Command(shell='rm -f %s %s.bai' % (q(bam), q(bam)),
                                    label='Round %d: clean up alignment' % i))

            # Re-chain: the next round polishes THIS round's output. The original
            # shell script had a typo here that silently kept re-polishing the
            # same input, so every round after the first was wasted work.
            current = os.path.join(out_dir, '%s.fasta' % prefix)

        final = os.path.join(proj.path, 'polish', 'polished.final.fasta')
        commands.append(Command(shell='cp %s %s' % (q(current), q(final)),
                                label='Copy final polished assembly'))
        return commands

    def outputs(self, proj):
        final = os.path.join(proj.path, 'polish', 'polished.final.fasta')
        return [final] if os.path.exists(final) else []


# --- 8. Hybrid / short-read assembly -----------------------------------------

class AssembleSpadesStep(Step):
    id = 'assemble_spades'
    title = 'Short-read / hybrid assembly'
    tool_name = 'SPAdes'
    icon = 'fa-solid fa-layer-group'
    description = ('SPAdes assembly from the short reads. When long reads and a '
                   'polished assembly are available they are supplied as extra '
                   'evidence and as trusted contigs, which is the hybrid route '
                   'from the Galaxy workflow.')

    def applies(self, proj):
        return proj.has_short

    def options(self, proj):
        opts = [
            threads_opt(help='SPAdes scales well; the default of 16 leaves room for a second job.'),
            Opt('memory', 'Memory limit', 'int', default=500, unit='GB',
                help='Upper bound on RAM (-m). The box has 1259 GB total.'),
            Opt('mode', 'Assembly mode', 'choice', default='--isolate',
                choices=[('--isolate', 'isolate — high-coverage isolate/multi-cell data (recommended)'),
                         ('', 'standard — no mode flag'),
                         ('--sc', 'sc — MDA single-cell data'),
                         ('--meta', 'meta — metagenomic data'),
                         ('--rna', 'rna — RNA-Seq (rnaSPAdes)'),
                         ('--plasmid', 'plasmid — plasmidSPAdes'),
                         ('--bio', 'bio — biosyntheticSPAdes'),
                         ('--metaviral', 'metaviral — virus detection'),
                         ('--metaplasmid', 'metaplasmid — plasmids in metagenomes'),
                         ('--rnaviral', 'rnaviral — virus assembly from RNA-Seq'),
                         ('--corona', 'corona — coronaSPAdes'),
                         ('--sewage', 'sewage — sewage mode')],
                help='Pipeline mode. Only one may be selected.'),
            Opt('careful', 'Careful mode', 'bool', default=False,
                help='Reduces mismatches and short indels (--careful).',
                warn='SPAdes rejects --careful together with isolate, meta, rna and the metagenomic modes.'),
            Opt('kmer_mode', 'K-mer selection', 'choice', default='auto',
                choices=[('auto', 'auto — let SPAdes choose'), ('manual', 'manual — specify a list')],
                help='SPAdes picks k-mer sizes from the read length by default.'),
            Opt('kmers', 'K-mer list', 'text', default='', placeholder='e.g. 21,33,55,77,99,127',
                help='Comma-separated odd k-mer sizes, used only when the selection above is manual (-k). The shell script used 99,127.'),
            Opt('cov_cutoff', 'Coverage cutoff', 'choice', default='auto',
                choices=[('off', 'off'), ('auto', 'auto'), ('value', 'fixed value')],
                help='Drop low-coverage edges (--cov-cutoff).'),
            Opt('cov_cutoff_value', 'Coverage cutoff value', 'float', default=None, advanced=True,
                help='Used only when the cutoff above is set to a fixed value.'),
            Opt('use_long_reads', 'Use long reads', 'bool', default=True,
                help='Supply the long reads as extra evidence (--nanopore / --pacbio, chosen from the declared type).'),
            Opt('use_trusted_contigs', 'Use polished assembly as trusted contigs', 'bool', default=True,
                help='Pass the polished long-read assembly as --trusted-contigs, exactly as the Galaxy workflow does.'),
            Opt('only_assembler', 'Skip error correction', 'bool', default=False, advanced=True,
                help='Run only the assembler, skipping the read error-correction stage (--only-assembler). Much faster on already-cleaned reads.'),
            Opt('phred_offset', 'Phred offset', 'choice', default='auto', advanced=True,
                choices=[('auto', 'auto'), ('33', '33'), ('64', '64')],
                help='Quality encoding offset (--phred-offset).'),
            Opt('checkpoints', 'Save checkpoints', 'choice', default='last', advanced=True,
                choices=[('', 'none'), ('last', 'last'), ('all', 'all')],
                help='Intermediate checkpoints, which is what makes --continue possible (--checkpoints).'),
            Opt('continue_run', 'Continue previous run', 'bool', default=False, advanced=True,
                help='Resume from the last checkpoint in the same output directory (--continue).'),
            Opt('disable_rr', 'Disable repeat resolution', 'bool', default=False, advanced=True,
                help='Skip the repeat resolution stage (--disable-rr).'),
        ]
        if proj.is_paired:
            opts.append(Opt('orientation', 'Read orientation', 'choice', default='fr', advanced=True,
                            choices=[('fr', 'fr — forward/reverse (standard Illumina)'),
                                     ('rf', 'rf — reverse/forward'), ('ff', 'ff — forward/forward')],
                            help='Paired-end library orientation.'))
        return opts

    def validate(self, proj, params, ctx=None):
        errors = []
        mode = params.get('mode') or ''
        if params.get('careful') and mode in ('--isolate', '--meta', '--rna',
                                              '--metaviral', '--metaplasmid',
                                              '--rnaviral', '--bio', '--sewage'):
            errors.append('SPAdes does not allow --careful together with %s. '
                          'Turn one of them off.' % mode)
        if params.get('kmer_mode') == 'manual':
            raw = (params.get('kmers') or '').strip()
            if not raw:
                errors.append('Manual k-mer selection needs a comma-separated list of sizes.')
            else:
                for part in raw.split(','):
                    part = part.strip()
                    if not part.isdigit():
                        errors.append('K-mer list must contain only numbers: "%s" is not one.' % part)
                    elif int(part) % 2 == 0:
                        errors.append('SPAdes requires odd k-mer sizes; %s is even.' % part)
                    elif int(part) > 127:
                        errors.append('SPAdes supports k-mer sizes up to 127; %s is too large.' % part)
        if params.get('cov_cutoff') == 'value' and not params.get('cov_cutoff_value'):
            errors.append('A fixed coverage cutoff needs a value.')
        return errors

    def build(self, proj, params, ctx=None):
        out_dir = os.path.join(proj.path, 'hybrid', 'spades')
        os.makedirs(out_dir, exist_ok=True)
        r1, r2 = current_short_reads(proj, ctx)

        argv = [tool('spades.py'), '-o', out_dir,
                '-t', str(proj.resolve_threads(params)),
                '-m', str(params.get('memory', 500))]
        if params.get('continue_run'):
            # --continue takes the output directory and nothing else.
            return [Command(argv=[tool('spades.py'), '--continue', '-o', out_dir],
                            label='SPAdes (continue)')]

        mode = params.get('mode') or ''
        if mode:
            argv.append(mode)
        if params.get('careful'):
            argv.append('--careful')

        if proj.short_type == 'sanger':
            argv += ['--sanger', r1]
        elif proj.is_paired and r2:
            argv += ['-1', r1, '-2', r2]
            if params.get('orientation') and params['orientation'] != 'fr':
                argv += ['--pe-or', '1', params['orientation']]
        else:
            if proj.short_type == 'iontorrent':
                argv.append('--iontorrent')
            argv += ['-s', r1]

        if params.get('use_long_reads', True) and proj.has_long:
            flag = proj.long_spec.get('spades', '--nanopore')
            for read_file in current_long_reads(proj, ctx):
                argv += [flag, read_file]

        if params.get('use_trusted_contigs', True):
            # Resolved from the plan, not from disk: when SPAdes is queued behind
            # the polishing step in the same run, the polished FASTA does not
            # exist yet at the moment this command line is built.
            trusted = latest_polished(proj, ctx)
            if trusted:
                argv += ['--trusted-contigs', trusted]

        if params.get('kmer_mode') == 'manual' and params.get('kmers'):
            argv += ['-k', str(params['kmers']).replace(' ', '')]

        cov = params.get('cov_cutoff') or 'auto'
        if cov == 'value':
            argv += ['--cov-cutoff', str(params.get('cov_cutoff_value'))]
        else:
            argv += ['--cov-cutoff', cov]

        if params.get('only_assembler'):
            argv.append('--only-assembler')
        if params.get('phred_offset') and params['phred_offset'] != 'auto':
            argv += ['--phred-offset', str(params['phred_offset'])]
        if params.get('checkpoints'):
            argv += ['--checkpoints', str(params['checkpoints'])]
        if params.get('disable_rr'):
            argv.append('--disable-rr')

        return [Command(argv=argv, label='SPAdes')]

    def outputs(self, proj):
        found = []
        for name in ('scaffolds.fasta', 'contigs.fasta', 'assembly_graph.gfa'):
            p = os.path.join(proj.path, 'hybrid', 'spades', name)
            if os.path.exists(p):
                found.append(p)
        return found


# --- 9. Assembly evaluation ---------------------------------------------------

class QuastStep(Step):
    id = 'eval_quast'
    title = 'Assembly metrics'
    tool_name = 'QUAST'
    icon = 'fa-solid fa-ruler-combined'
    description = ('Contiguity and quality metrics for every assembly produced '
                   'in this project, compared side by side in a single report.')

    def applies(self, proj):
        # Shown as soon as the project can produce an assembly at all, not only
        # once one exists, so it can be queued in the same run as the assembler.
        return proj.has_long or proj.has_short

    def options(self, proj):
        return [
            threads_opt(default=8),
            Opt('compare_all', 'Compare every assembly', 'bool', default=True,
                help='Include the Flye draft, each polishing round and the SPAdes assembly in one report, which is the clearest way to see whether polishing helped.'),
            Opt('reference', 'Reference genome', 'text', default='', advanced=True,
                placeholder='absolute path to a FASTA',
                help='Optional reference for misassembly and genome-fraction statistics (-r).'),
            Opt('eukaryote', 'Eukaryotic genome', 'bool', default=True,
                help='Affects gene prediction (-e). Haemosporidians are eukaryotes.'),
            Opt('min_contig', 'Minimum contig length', 'int', default=500, unit='bp',
                help='Contigs shorter than this are ignored (-m).'),
            Opt('est_ref_size', 'Estimated reference size', 'int', advanced=True, unit='bp',
                help='Enables NGx metrics without a reference (--est-ref-size).'),
            Opt('kmer_stats', 'K-mer quality metrics', 'bool', default=False, advanced=True,
                help='Compute k-mer based metrics (-k). Slower and memory hungry.'),
            Opt('gene_finding', 'Predict genes', 'bool', default=False, advanced=True,
                help='Run gene prediction (-f).'),
            Opt('rna_finding', 'Predict rRNA genes', 'bool', default=False, advanced=True,
                help='Detect ribosomal RNA genes with Barrnap (--rna-finding).'),
            Opt('circos', 'Draw Circos plot', 'bool', default=False, advanced=True, help='Requires a reference (--circos).'),
        ]

    def _assemblies(self, proj, compare_all, ctx):
        items = planned_assemblies(proj, ctx)
        if not compare_all and items:
            items = items[-1:]
        return items

    def validate(self, proj, params, ctx=None):
        if not self._assemblies(proj, True, ctx):
            return ['No assembly will exist when this step runs. Queue an '
                    'assembly step before it, or run it after one finishes.']
        return []

    def build(self, proj, params, ctx=None):
        out_dir = os.path.join(proj.path, 'reports', 'quast')
        os.makedirs(out_dir, exist_ok=True)
        items = self._assemblies(proj, params.get('compare_all', True), ctx)

        argv = [tool('quast.py'), '-o', out_dir,
                '-t', str(proj.resolve_threads(params)),
                '-m', str(params.get('min_contig', 500)),
                '-l', ', '.join(label for _, label in items)]
        if params.get('reference'):
            argv += ['-r', str(params['reference'])]
        if params.get('eukaryote', True):
            argv.append('--eukaryote')
        if params.get('est_ref_size'):
            argv += ['--est-ref-size', str(params['est_ref_size'])]
        if params.get('kmer_stats'):
            argv.append('-k')
        if params.get('gene_finding'):
            argv.append('-f')
        if params.get('rna_finding'):
            argv.append('--rna-finding')
        if params.get('circos') and params.get('reference'):
            argv.append('--circos')
        argv += [path for path, _ in items]
        return [Command(argv=argv, label='QUAST')]

    def outputs(self, proj):
        report = os.path.join(proj.path, 'reports', 'quast', 'report.html')
        return [report] if os.path.exists(report) else []


class BuscoStep(Step):
    id = 'eval_busco'
    title = 'Gene completeness'
    tool_name = 'BUSCO'
    icon = 'fa-solid fa-clipboard-check'
    description = ('Fraction of the expected single-copy orthologues recovered '
                   'by the assembly. The single most informative number for '
                   'whether an assembly is usable.')

    def applies(self, proj):
        return proj.has_long or proj.has_short

    def options(self, proj):
        return [
            threads_opt(default=16),
            Opt('lineage', 'Lineage dataset', 'choice', default='apicomplexa_odb10',
                choices=[('apicomplexa_odb10', 'apicomplexa_odb10 — Apicomplexa'),
                         ('plasmodium_odb10', 'plasmodium_odb10 — Plasmodium'),
                         ('eukaryota_odb10', 'eukaryota_odb10 — Eukaryota (broad)'),
                         ('alveolata_odb10', 'alveolata_odb10 — Alveolata'),
                         ('aves_odb10', 'aves_odb10 — Birds (host control)'),
                         ('bacteria_odb10', 'bacteria_odb10 — Bacteria (contamination check)')],
                help='Reference orthologue set (-l). Downloaded automatically on first use.'),
            Opt('mode', 'Assessment mode', 'choice', default='genome',
                choices=[('genome', 'genome'), ('transcriptome', 'transcriptome'), ('proteins', 'proteins')],
                help='What kind of sequence is being assessed (-m).'),
            Opt('target', 'Assembly to assess', 'choice', default='best',
                choices=[('best', 'Most refined assembly available'),
                         ('flye', 'Flye draft'),
                         ('polished', 'Final polished assembly'),
                         ('spades', 'SPAdes scaffolds')],
                help='Which assembly to run against.'),
            Opt('augustus', 'Use Augustus', 'bool', default=False, advanced=True,
                help='Use Augustus instead of the default Metaeuk gene predictor (--augustus).'),
            Opt('offline', 'Offline mode', 'bool', default=False, advanced=True,
                help='Do not attempt to download datasets (--offline). Requires a local dataset path.'),
        ]

    def _target(self, proj, choice, ctx=None):
        ctx = _ctx(proj, ctx)
        if choice == 'flye':
            return flye_assembly(proj) if ctx.has_run('assemble_flye') else None
        if choice == 'polished':
            return polished_assembly(proj) if ctx.has_run('polish_pilon') else None
        if choice == 'spades':
            return spades_assembly(proj) if ctx.has_run('assemble_spades') else None
        return best_assembly(proj, ctx)

    def validate(self, proj, params, ctx=None):
        if not self._target(proj, params.get('target') or 'best', ctx):
            return ['The selected assembly will not exist when this step runs. '
                    'Queue the assembly step before it, or pick another target.']
        if not os.path.exists(BUSCO_BIN):
            return ['BUSCO is not installed in %s.' % BUSCO_BIN]
        return []

    def build(self, proj, params, ctx=None):
        target = self._target(proj, params.get('target') or 'best', ctx)
        out_dir = os.path.join(proj.path, 'reports', 'busco')
        os.makedirs(out_dir, exist_ok=True)
        argv = [BUSCO_BIN, '-i', target, '-o', 'busco', '--out_path', out_dir,
                '-l', params.get('lineage') or 'apicomplexa_odb10',
                '-m', params.get('mode') or 'genome',
                '-c', str(proj.resolve_threads(params)), '-f']
        if params.get('augustus'):
            argv.append('--augustus')
        if params.get('offline'):
            argv.append('--offline')
        q = shlex.quote
        line = 'PATH=%s:"$PATH" %s' % (q(BUSCO_ENV_BIN),
                                        ' '.join(q(a) for a in argv))
        return [Command(shell=line, label='BUSCO')]

    def outputs(self, proj):
        out_dir = os.path.join(proj.path, 'reports', 'busco', 'busco')
        found = []
        if os.path.isdir(out_dir):
            for entry in os.listdir(out_dir):
                if entry.startswith('short_summary') and entry.endswith('.txt'):
                    found.append(os.path.join(out_dir, entry))
        return found


# --- 10. Aggregated report ----------------------------------------------------

class MultiqcStep(Step):
    id = 'report_multiqc'
    title = 'Aggregated report'
    tool_name = 'MultiQC'
    icon = 'fa-solid fa-layer-group'
    description = ('Collects the output of every tool that ran -- FastQC, fastp, '
                   'fastplong, bowtie2, samtools, QUAST and BUSCO -- into one '
                   'interactive HTML report, so the whole project can be read '
                   'in a single page instead of a dozen separate ones. Run it '
                   'last, or re-run it any time to pick up new results.')

    def applies(self, proj):
        return proj.has_long or proj.has_short

    def options(self, proj):
        author = proj.data.get('author') or ''
        return [
            Opt('title', 'Report title', 'text', default=proj.name,
                help='Shown at the top of the report (--title).'),
            Opt('comment', 'Report comment', 'text',
                default=('Analysis by %s' % author) if author else '',
                help='Free-text note included in the report header (--comment). '
                     'Pre-filled with the project author so a shared HTML file '
                     'still says who produced it.'),
            Opt('flat', 'Static plots', 'bool', default=False, advanced=True,
                help='Render flat images instead of interactive plots (--flat). '
                     'Smaller file, useful for very large projects.'),
            Opt('interactive', 'Force interactive plots', 'bool', default=False, advanced=True,
                help='Keep plots interactive even past the sample-count threshold (--interactive).'),
            Opt('export_plots', 'Export plot images', 'bool', default=False, advanced=True,
                help='Also write the individual plots as files (--export).'),
        ]

    def validate(self, proj, params, ctx=None):
        if not os.path.exists(tool('multiqc')):
            return ['MultiQC is not installed in %s.' % tool('multiqc')]
        return []

    def build(self, proj, params, ctx=None):
        out_dir = os.path.join(proj.path, 'multiqc')
        os.makedirs(out_dir, exist_ok=True)
        reports = os.path.join(proj.path, 'reports')

        # Scan only the reports tree. Pointing MultiQC at the project root would
        # make it walk hundreds of gigabytes of FASTQ for no benefit.
        argv = [tool('multiqc'), reports, '-o', out_dir, '--force',
                '--title', params.get('title') or proj.name]
        if params.get('comment'):
            argv += ['--comment', str(params['comment'])]
        if params.get('flat'):
            argv.append('--flat')
        if params.get('interactive'):
            argv.append('--interactive')
        if params.get('export_plots'):
            argv.append('--export')
        return [Command(argv=argv, label='MultiQC')]

    def outputs(self, proj):
        out_dir = os.path.join(proj.path, 'multiqc')
        if not os.path.isdir(out_dir):
            return []
        return [os.path.join(out_dir, name)
                for name in sorted(os.listdir(out_dir)) if name.endswith('.html')]


# ==============================================================================
#  Shared host-genome library
# ==============================================================================
# Host indexes are expensive: bowtie2-build on a ~1 Gb bird genome runs for
# hours. They are built once per host genome and reused by every project that
# declares the same host.

def host_dir(host):
    return os.path.join(HOSTS_DIR, host['slug'])


def host_bowtie2_prefix(host):
    return os.path.join(host_dir(host), 'index', 'bowtie2', host['slug'])


def host_minimap2_index(host):
    return os.path.join(host_dir(host), 'index', 'minimap2', '%s.mmi' % host['slug'])


def host_bowtie2_ready(host):
    prefix = host_bowtie2_prefix(host)
    return os.path.exists(prefix + '.1.bt2') or os.path.exists(prefix + '.1.bt2l')


def host_minimap2_ready(host):
    mmi = host_minimap2_index(host)
    return os.path.exists(mmi) and os.path.getsize(mmi) > 0


def host_index_in_progress(host):
    """True while a bowtie2-build is still writing this host's index.

    bowtie2-build works through *.bt2.tmp files and renames them at the end, so
    their presence without a finished index means a build is under way. Starting
    a second one would clear those temporaries out from under the first.
    """
    index_dir = os.path.dirname(host_bowtie2_prefix(host))
    if not os.path.isdir(index_dir):
        return False
    has_tmp = any(n.endswith('.tmp') for n in os.listdir(index_dir))
    return has_tmp and not host_bowtie2_ready(host)


def build_minimap2_index_commands(host, threads, preset='map-ont'):
    """Commands that build and verify the cached minimap2 index.

    The directory is created inside the script rather than from Flask, and the
    result is checked afterwards, because minimap2 exits 0 after building the
    index in memory even when it cannot write the file. Without the check the
    step reports success and the next command fails on a missing index.
    """
    mmi = host_minimap2_index(host)
    q = shlex.quote
    return [
        Command(shell='mkdir -p %s' % q(os.path.dirname(mmi)),
                label='Prepare the host index directory'),
        Command(argv=[tool('minimap2'), '-t', str(threads), '-x', preset,
                      '-d', mmi, host['fasta']],
                label='Build minimap2 index (cached for reuse)'),
        Command(shell='test -s %s' % q(mmi),
                label='Verify the minimap2 index was written'),
    ]


def build_bowtie2_index_commands(host, threads):
    """Commands that build and verify the cached bowtie2 index."""
    prefix = host_bowtie2_prefix(host)
    q = shlex.quote
    return [
        # An interrupted bowtie2-build leaves *.bt2.tmp files behind that make
        # the next run fail; clear them before starting.
        Command(shell='mkdir -p %s && rm -f %s*.bt2.tmp %s*.bt2l.tmp'
                      % (q(os.path.dirname(prefix)), q(prefix), q(prefix)),
                label='Prepare the host index directory'),
        Command(argv=[tool('bowtie2-build'), '--threads', str(threads),
                      host['fasta'], prefix],
                label='Build bowtie2 index (cached for reuse)'),
        Command(shell='test -s %s.1.bt2 || test -s %s.1.bt2l' % (q(prefix), q(prefix)),
                label='Verify the bowtie2 index was written'),
    ]


# ==============================================================================
#  Registry
# ==============================================================================

ALL_STEPS = [
    SampleReadsStep(),
    ReadQcStep(),
    CleanLongStep(),
    CleanShortStep(),
    HostRemoveLongStep(),
    HostRemoveShortStep(),
    AssembleFlyeStep(),
    PolishPilonStep(),
    AssembleSpadesStep(),
    QuastStep(),
    BuscoStep(),
    MultiqcStep(),
]

STEPS_BY_ID = {s.id: s for s in ALL_STEPS}


def steps_for(proj):
    """The steps that apply to this project, in execution order."""
    return [s for s in ALL_STEPS if s.applies(proj)]


def get_step(step_id):
    return STEPS_BY_ID.get(step_id)


def defaults_for(step, proj):
    """Default parameter dict for a step, used when nothing has been saved yet."""
    out = {}
    for opt in step.options(proj):
        if opt.default is not None:
            out[opt.name] = opt.default
    return out
