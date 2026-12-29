#!/usr/bin/env python3
"""Protein FASTA -> sequence families, annotations, structures and one HTML report."""
import argparse
from datetime import datetime, timezone
import fcntl
import importlib.util
import json
import logging
import math
from pathlib import Path
import shutil
import subprocess
import sys

from Bio import SeqIO
from common import open_fasta, sha256, versions
import structure_followup as structures
from filter_eet_candidates import run_filter, VERSION as FILTER_VERSION

ROOT = Path(__file__).resolve().parent
LOG = logging.getLogger('eet-pipeline')
VERSION = '2.0.0'


def utc():
    return datetime.now(timezone.utc).isoformat()


def database_file(path):
    path = path.resolve()
    return path if path.is_file() else Path(str(path) + '.dmnd')


def prediction_command(args):
    if args.esmfold_env:
        conda = shutil.which('conda')
        if not conda:
            raise ValueError('--esmfold-env requires conda on PATH')
        kind = '-p' if '/' in args.esmfold_env or '\\' in args.esmfold_env else '-n'
        return [conda, 'run', '--no-capture-output', kind, args.esmfold_env, 'python']
    return [sys.executable]


def preflight(args):
    if not args.input.is_file():
        raise ValueError(f'Protein FASTA not found: {args.input}')
    args.nr_db = database_file(args.nr_db)
    if not args.nr_db.is_file():
        raise ValueError(f'DIAMOND NR database not found: {args.nr_db}')
    reference = args.hmm or args.cdd
    if not reference.exists():
        raise ValueError(f'Domain reference not found: {reference}')
    if args.cdd and not (args.cdd / 'cdd_manifest.json').is_file():
        raise ValueError('CDD needs a prepared snapshot with cdd_manifest.json; see CDD.md')
    if args.filter_annotations and not args.filter_annotations.is_file():
        raise ValueError(f'Candidate-filter annotations not found: {args.filter_annotations}')
    if args.dnaj_only and not args.filter_annotations:
        raise ValueError('--dnaj-only requires --filter-annotations')
    if args.filter_annotations and args.cluster_predictions:
        raise ValueError('Filtering rebuilds sequence families; omit the old --cluster-predictions CSV and relabel the new families afterward')
    for path in [args.input, args.nr_db, reference, args.cluster_predictions, args.filter_annotations]:
        if path is not None and (args.output == path.resolve() or args.output in path.resolve().parents):
            raise ValueError('Output must not contain the input FASTA or reference/prediction files')
    if args.threads < 1 or not math.isfinite(args.inflation) or args.inflation <= 1:
        raise ValueError('Threads must be positive and MCL inflation must be greater than 1')
    for value in [args.structure_identity, args.structure_coverage]:
        if not math.isfinite(value) or not 0 < value <= 100:
            raise ValueError('Structure identity and coverage are percentages in (0,100]')
    if not math.isfinite(args.tm_score) or not 0 < args.tm_score <= 1:
        raise ValueError('TM-score must be in (0,1]')
    if args.esmfold_env and not args.predict_missing:
        raise ValueError('--esmfold-env is used with --predict-missing')
    binaries = ['diamond', 'mcl', 'mcxload', 'mafft', 'foldseek']
    missing = [name for name in binaries if not shutil.which(name)]
    if not (shutil.which('FastTree') or shutil.which('fasttree')):
        missing.append('FastTree')
    if args.cdd:
        for name in ['blast_formatter', 'rpsbproc']:
            if not shutil.which(name): missing.append(name)
        if not (shutil.which('rpsblast') or shutil.which('rpsblast+')): missing.append('rpsblast')
    if missing:
        raise ValueError('Missing executables: ' + ', '.join(missing) + '. Install environment.yml; CDD also needs blast and rpsbproc.')
    for module in ['pyhmmer', 'networkx', 'matplotlib', 'requests', 'numpy', 'scipy', 'umap']:
        if importlib.util.find_spec(module) is None:
            raise ValueError(f'Missing Python dependency {module}; install requirements.txt or environment.yml')
    if args.predict_missing:
        check = prediction_command(args) + ['-c',
            "import torch, esm; assert hasattr(esm.pretrained, 'esmfold_v1'), 'fair-esm ESMFold v1 is required'; "
            + ("assert torch.cuda.is_available(), 'CUDA requested but unavailable'" if args.device == 'cuda' else "print('ESMFold imports OK')")]
        result = subprocess.run(check, capture_output=True, text=True)
        if result.returncode:
            raise ValueError('ESMFold is not ready. Use an installed fair-esm/OpenFold environment via --esmfold-env.\n' + result.stderr[-2000:])
    return {name: shutil.which(name) for name in binaries}


def normalize_input(source, destination):
    records = []
    seen = set()
    with open_fasta(source) as handle:
        for record in SeqIO.parse(handle, 'fasta'):
            if record.id in seen:
                raise ValueError(f'Duplicate protein ID {record.id!r}; make FASTA IDs globally unique')
            sequence = str(record.seq).upper().rstrip('*')
            if not sequence or set(sequence) - set('ACDEFGHIKLMNPQRSTVWYBXZJUO'):
                raise ValueError(f'{record.id}: invalid amino-acid sequence or internal stop')
            seen.add(record.id)
            records.append((record.description, sequence))
    if not records:
        raise ValueError('Empty protein FASTA')
    structures.atomic_text(destination, ''.join(f'>{header}\n{sequence}\n' for header, sequence in records))
    return len(records)


def run_child(name, command, output, manifest):
    log = output / 'logs' / (name + '.log')
    manifest['current_stage'] = name
    manifest['stages'][name] = {'status': 'running', 'started_utc': utc(), 'command': list(map(str, command)), 'log': str(log.relative_to(output))}
    structures.write_json(output / 'pipeline_manifest.json', manifest)
    LOG.info('%s — log: %s', name, log)
    with log.open('w') as handle:
        result = subprocess.run(list(map(str, command)), stdout=handle, stderr=subprocess.STDOUT)
    stage = manifest['stages'][name]
    stage.update(completed_utc=utc(), returncode=result.returncode)
    stage['status'] = 'complete' if result.returncode == 0 else 'failed'
    structures.write_json(output / 'pipeline_manifest.json', manifest)
    # Inference can finish its queue with per-sequence failures. Keep these in the
    # report and logs instead of discarding successful models.
    if result.returncode == 2 and name == 'esmfold':
        manifest['warnings'].append('Some ESMFold predictions failed; see logs/esmfold.log and structure_analysis/prediction_attempts.jsonl.')
        return
    if result.returncode:
        tail = '\n'.join(log.read_text(errors='replace').splitlines()[-15:])
        raise ValueError(f'{name} failed (exit {result.returncode}). See {log}\n{tail}')


def run(args):
    args.input, args.output = args.input.resolve(), args.output.resolve()
    tools = preflight(args)
    database = args.nr_db.stat()
    config = {
        'input_sha256': sha256(args.input), 'nr_db': str(args.nr_db),
        'nr_db_stat': [database.st_size, database.st_mtime_ns],
        'domain_reference': str((args.hmm or args.cdd).resolve()),
        'domain_reference_sha256': sha256(args.hmm or (args.cdd / 'cdd_manifest.json')),
        'inflation': args.inflation, 'structure_identity': args.structure_identity,
        'structure_coverage': args.structure_coverage,
    }
    if args.filter_annotations:
        config['candidate_filter'] = {'annotations_sha256': sha256(args.filter_annotations),
                                      'rules_version': FILTER_VERSION}
        if args.dnaj_only:
            config['candidate_filter']['dnaj_only'] = True
    if args.output.exists() and any(args.output.iterdir()):
        old = args.output / 'pipeline_manifest.json'
        if not old.is_file() or structures.read_json(old).get('workflow') != 'eet_sequence_structures':
            raise ValueError('Choose an empty output directory or an existing eet_pipeline output')
        if structures.read_json(old).get('inputs') != config:
            raise ValueError('Inputs or search settings changed. Choose a new output directory; completed data are preserved.')
    args.output.mkdir(parents=True, exist_ok=True)
    lock = (args.output / '.eet.lock').open('a')
    try:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        lock.close()
        raise ValueError('Another eet_pipeline process is using this output directory') from exc
    manifest = {'workflow': 'eet_sequence_structures', 'version': VERSION, 'status': 'running',
                'started_utc': utc(), 'inputs': config, 'parameters': {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
                'stages': {}, 'warnings': [], 'software': versions(['biopython', 'pyhmmer', 'requests', 'umap-learn']), 'tools': tools}
    try:
        (args.output / 'logs').mkdir(exist_ok=True)
        structures.write_json(args.output / 'pipeline_manifest.json', manifest)
        normalized = args.output / 'proteins.faa'
        source = args.input
        if args.filter_annotations:
            manifest['candidate_filter'] = run_filter(args.filter_annotations, args.output / 'candidate_filter',
                                                       args.input, dnaj_only=args.dnaj_only)
            source = args.output / 'candidate_filter' / 'retained.faa'
            LOG.info('Candidate filter retained %s of %s proteins; see candidate_filter/filter_decisions.tsv',
                     manifest['candidate_filter']['retained_proteins'], manifest['candidate_filter']['input_proteins'])
        manifest['proteins'] = normalize_input(source, normalized)
        sequence = args.output / 'sequence'
        sequence_cmd = [sys.executable, ROOT / 'protein_pipeline.py', '-i', normalized, '-o', sequence,
                        '--nr-db', args.nr_db, '-t', args.threads, '--inflation', args.inflation,
                        '--nr-max-target-seqs', 100, '--structure-hits', '--resume']
        if args.hmm:
            sequence_cmd += ['--hmm', args.hmm]
        else:
            sequence_cmd += ['--domain-db', 'cdd', '--cdd', args.cdd]
        if args.tmpdir:
            sequence_cmd += ['--tmpdir', args.tmpdir]
        if args.cluster_predictions:
            sequence_cmd += ['--cluster-predictions', args.cluster_predictions]
        run_child('sequence_families', sequence_cmd, args.output, manifest)
        from consolidated_report import generate
        if not (args.output / 'index.html').is_file():
            generate(args.output, manifest)
        retrieval = args.output / 'structures'
        run_child('structure_retrieval', [sys.executable, ROOT / 'nr_to_structures.py', '-i', normalized,
                  '--db', args.nr_db, '--hits', sequence / 'nr_annotated' / 'structure_hits.tsv', '-o', retrieval,
                  '-t', args.threads, '--min-identity', args.structure_identity,
                  '--min-query-cover', args.structure_coverage, '--min-target-cover', args.structure_coverage], args.output, manifest)
        analysis = args.output / 'structure_analysis'
        run_child('structure_preparation', [sys.executable, ROOT / 'structure_followup.py', 'prepare',
                  '-i', retrieval, '-a', sequence / 'cluster_report_sequences.html', '-o', analysis], args.output, manifest)
        if args.predict_missing:
            run_child('esmfold', [*prediction_command(args), ROOT / 'structure_followup.py', 'predict', '-o', analysis,
                      '--device', args.device, '-t', args.threads], args.output, manifest)
        run_child('structure_clustering', [sys.executable, ROOT / 'structure_followup.py', 'cluster', '-o', analysis,
                  '-t', args.threads, '--tm-score', args.tm_score], args.output, manifest)
        run_child('structure_atlas', [sys.executable, ROOT / 'structure_atlas.py', '-i', analysis,
                  '-t', args.threads, '--min-tm', args.tm_score], args.output, manifest)
        retrieval_summary = structures.read_json(retrieval / 'summary.json')
        if retrieval_summary['queries_with_lookup_errors_or_limits']:
            manifest['warnings'].append(f"{retrieval_summary['queries_with_lookup_errors_or_limits']} proteins had structure lookup errors or candidate limits; see structures/results.tsv.")
        unsupported = analysis / 'unsupported_sequences.tsv'
        if args.predict_missing and unsupported.exists() and structures.read_tsv(unsupported):
            manifest['warnings'].append('Ambiguous/nonstandard sequences were skipped by ESMFold; see structure_analysis/unsupported_sequences.tsv.')
        manifest.update(status='complete_with_warnings' if manifest['warnings'] else 'complete', completed_utc=utc(), current_stage=None)
        structures.write_json(args.output / 'pipeline_manifest.json', manifest)
        generate(args.output, manifest)
        LOG.info('Complete: %s', args.output / 'index.html')
    except (Exception, KeyboardInterrupt) as exc:
        manifest.update(status='interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed', error=str(exc))
        structures.write_json(args.output / 'pipeline_manifest.json', manifest)
        if (args.output / 'sequence' / 'cluster_report_sequences.html').is_file():
            try:
                from consolidated_report import generate
                generate(args.output, manifest)
            except Exception:
                LOG.exception('Could not refresh the partial report; existing analysis files are preserved')
        raise
    finally:
        lock.close()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('-i', '--input', type=Path, required=True, help='Protein FASTA; .gz supported; globally unique IDs')
    p.add_argument('-o', '--output', type=Path, required=True, help='Output directory; matching completed work resumes automatically')
    p.add_argument('--nr-db', type=Path, required=True, help='Local NR DIAMOND database (.dmnd or prefix)')
    domain = p.add_mutually_exclusive_group(required=True)
    domain.add_argument('--hmm', type=Path, help='Pfam/custom HMM database, normally Pfam-A.hmm')
    domain.add_argument('--cdd', type=Path, help='Prepared CDD snapshot instead of Pfam; needs blast and rpsbproc')
    p.add_argument('-t', '--threads', type=int, default=8)
    p.add_argument('--tmpdir', type=Path, help='DIAMOND scratch on a filesystem with sufficient space')
    p.add_argument('--inflation', type=float, default=2.0, help='MCL sequence-family granularity')
    p.add_argument('--structure-identity', type=float, default=95, help='Minimum identity percent for NR candidates AND downloaded chains')
    p.add_argument('--structure-coverage', type=float, default=95, help='Minimum coverage percent of both query and NR subject/downloaded chain')
    p.add_argument('--tm-score', type=float, default=.5, help='Structural grouping/map cutoff; structural alignment coverage stays at 80%%')
    p.add_argument('--predict-missing', action='store_true', help='Run/resume ESMFold for unresolved sequences; can be slow on CPU')
    p.add_argument('--esmfold-env', help='Existing Conda environment name/path for ESMFold; otherwise use the active Python')
    p.add_argument('--device', choices=['cpu', 'cuda'], default='cpu', help='ESMFold device when prediction is enabled')
    p.add_argument('--cluster-predictions', type=Path, help='Optional existing family-label CSV; no paid LLM requests run automatically')
    p.add_argument('--filter-annotations', type=Path,
                   help='Existing report/annotation JSON for this FASTA; exclude concordant DnaJ/UvrA proteins before clustering, with an audit')
    p.add_argument('--dnaj-only', action='store_true',
                   help='With --filter-annotations: exclude only supported DnaJ proteins and retain UvrA')
    args = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    try:
        run(args)
    except (ValueError, OSError, RuntimeError, KeyError) as exc:
        LOG.error('%s', exc)
        return 2
    except KeyboardInterrupt:
        LOG.error('Interrupted. Rerun the same command to resume verified work.')
        return 130
    return 0


if __name__ == '__main__':
    sys.exit(main())
