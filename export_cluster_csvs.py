#!/usr/bin/env python3
"""Export saved NR/domain results to one compact CSV per protein cluster.

Python >=3.9 standard library only. No sequence searches or external programs.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import sys
import tempfile

from annotate_clusters_nr import clean_title, records, SUFFIXES
from protein_motifs import characterize, PATTERNS, SOURCES

LOG = logging.getLogger('export-cluster-csvs')
FIELDS = ['protein_id', 'top_nr_product', 'top_nr_taxon', 'domains', 'heme_motif_count']
TOOL = 'export_cluster_csvs'


def digest(path):
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            result.update(block)
    return result.hexdigest()


def table(path, required):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f'{path}: missing TSV columns {sorted(missing)}')
        rows = []
        for line, row in enumerate(reader, 2):
            if None in row or any(row.get(k) is None for k in required):
                raise ValueError(f'{path}:{line}: malformed TSV row')
            rows.append(row)
    return rows


def by_protein(path, required):
    result = {}
    for row in table(path, ['protein_id', *required]):
        pid = row['protein_id']
        if not pid or pid in result:
            raise ValueError(f'{path}: empty or repeated protein ID {pid!r}; IDs must be unique')
        result[pid] = row
    if not result:
        raise ValueError(f'{path}: no protein records')
    return result


def split_title(text):
    """Extract the final balanced [organism] suffix in an NR-style title.

    This is the organism string recorded in the saved title, not a taxonomic
    lookup, lineage, gene-source organism, or assignment of the query protein.
    Earlier product brackets, e.g. [2Fe-2S], remain part of the product.
    """
    text = text.strip()
    if text.endswith(']'):
        depth = 0
        for pos in range(len(text)-1, -1, -1):
            if text[pos] == ']':
                depth += 1
            elif text[pos] == '[':
                depth -= 1
                if depth == 0:
                    product, taxon = text[:pos].rstrip(), text[pos+1:-1].strip()
                    if product and taxon and pos > 0 and text[pos-1].isspace():
                        return product, taxon
                    break
    return text, 'Unavailable'


def nr_description(row):
    status = row['status']
    if status == 'no_qualifying_hit':
        return 'No qualifying NR hit', 'Unavailable'
    if status not in ['hit', 'hit_title_unavailable']:
        raise ValueError(f"{row['protein_id']}: unsupported NR status {status!r}")
    title = (row.get('annotation') or '').strip()
    if not title:
        title = clean_title(row.get('nr_title', ''), row.get('nr_hit', ''))
    if not title or status == 'hit_title_unavailable':
        return 'NR hit; description unavailable', 'Unavailable'
    return split_title(title)


def valid_cluster(cluster):
    if not cluster or cluster in ['.', '..'] or any(c in cluster for c in '/\\\0\r\n'):
        raise ValueError(f'Unsafe/empty cluster ID {cluster!r}; cluster IDs must be filename components')


def protein_files(proteins, membership, nr_annotations):
    if proteins is None:
        candidates = ([membership.parent/'clusters'] if membership else []) + [nr_annotations.parent]
        proteins = next((p for p in candidates if p.is_dir() and any(
            f.is_file() and f.name.lower().endswith(SUFFIXES) for f in p.iterdir())), None)
    if proteins is None:
        raise ValueError('Heme motif counts require sequences: supply --proteins input.faa or a cluster FASTA folder')
    proteins = Path(proteins)
    if proteins.is_file():
        return [proteins]
    if proteins.is_dir():
        files = sorted(p for p in proteins.iterdir() if p.is_file() and p.name.lower().endswith(SUFFIXES))
        if files:
            return files
    raise ValueError(f'{proteins}: no protein FASTA files; supply --proteins FILE_OR_FOLDER')


def motif_counts(files):
    result = {}
    for path in files:
        for header, sequence in records(path):
            pid, sequence = header.split()[0], sequence.upper().rstrip('*')
            if pid in result:
                raise ValueError(f'{path}: repeated protein ID {pid!r} in FASTA inputs')
            if not sequence or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWYBXZJUO]+', sequence):
                raise ValueError(f'{path}: invalid/empty protein sequence or internal stop for {pid}')
            counts, _ = characterize(sequence)
            result[pid] = counts['cxxch_count']
    return result


def export_csvs(membership, nr_annotations, domains, output, force=False, proteins=None):
    """Validate the whole join before writing; membership overrides saved grouping."""
    domains, nr_annotations, output = map(Path, [domains, nr_annotations, output])
    membership = Path(membership) if membership else None
    architecture = domains/'protein_architectures.tsv' if domains.is_dir() else domains
    inventory = architecture.parent/'model_inventory.tsv'
    sequences = protein_files(proteins, membership, nr_annotations)
    paths = [nr_annotations, architecture, *([membership] if membership else []),
             *([inventory] if inventory.is_file() else []), *sequences]
    for path in paths:
        if not path.is_file():
            raise ValueError(f'Missing saved results: {path}; supply existing NR and domain output paths')
        if output.resolve() == path.resolve() or output.resolve() in path.resolve().parents:
            raise ValueError('Use a dedicated CSV output folder that does not contain input tables')
    architectures = by_protein(architecture, ['domain_set'])
    nr = by_protein(nr_annotations, ['annotation', 'status'])
    if membership:
        members = by_protein(membership, ['cluster'])
    else:
        if any(not row.get('cluster') for row in architectures.values()):
            raise ValueError('Single-FASTA domain results need --membership /path/to/membership.tsv')
        members = architectures
    hemes = motif_counts(sequences)
    for label, rows in [('NR annotation', nr), ('domain architecture', architectures), ('protein FASTA', hemes)]:
        missing, extra = set(members)-set(rows), set(rows)-set(members)
        if missing or extra:
            raise ValueError(f'{label} protein IDs differ from membership: {len(missing)} missing '
                             f'({", ".join(sorted(missing)[:3])}); {len(extra)} extra '
                             f'({", ".join(sorted(extra)[:3])}). Use matching saved result sets.')
    names = {}
    if inventory.is_file():
        for row in table(inventory, ['accession', 'name']):
            if row['accession'] in names and names[row['accession']] != row['name']:
                raise ValueError(f'{inventory}: conflicting names for {row["accession"]}')
            names[row['accession']] = row['name']
    # Older outputs can supply names in parallel with their domain sets.
    for row in architectures.values():
        accessions = list(filter(None, row['domain_set'].split(';')))
        labels = (row.get('domain_names') or '').split(';')
        if len(labels) == len(accessions):
            for accession, name in zip(accessions, labels):
                if name:
                    names.setdefault(accession, name)
    clusters = defaultdict(list)
    counts = Counter()
    for pid, member in members.items():
        cluster = member['cluster']
        valid_cluster(cluster)
        product, taxon = nr_description(nr[pid])
        accessions = sorted(set(filter(None, architectures[pid]['domain_set'].split(';'))),
                            key=lambda a: (names.get(a, a), a))
        labels = [f'{names[a]} [{a}]' if names.get(a) else a for a in accessions]
        clusters[cluster].append(dict(protein_id=pid, top_nr_product=product, top_nr_taxon=taxon,
                                     domains='|'.join(labels), heme_motif_count=hemes[pid]))
        counts['proteins'] += 1
        counts['no_nr_hit'] += nr[pid]['status'] == 'no_qualifying_hit'
        counts['taxon_unavailable'] += taxon == 'Unavailable'
        counts['no_domains'] += not accessions
        counts['canonical_heme_motifs'] += hemes[pid]
        counts['domain_cluster_assignments_overridden'] += bool(membership and architectures[pid].get('cluster')
                                                                and architectures[pid]['cluster'] != cluster)
    manifest_path = output/'export_manifest.json'
    previous = {}
    if output.exists() and any(output.iterdir()):
        if not force:
            raise ValueError(f'{output} is not empty; use --force to refresh only generated CSVs')
        if not manifest_path.is_file():
            raise ValueError(f'{output} is not a managed CSV export; choose a new output folder')
        previous = json.loads(manifest_path.read_text())
        if previous.get('tool') != TOOL:
            raise ValueError(f'{output} belongs to another analysis; choose a new output folder')
        for name in previous.get('generated_files', []):
            if Path(name).name != name or not name.endswith('.csv'):
                raise ValueError(f'{manifest_path}: invalid generated filename')
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.cluster-csv-', dir=output.parent) as temporary:
        staging = Path(temporary)
        for cluster, rows in clusters.items():
            with (staging/f'{cluster}.csv').open('w', encoding='utf-8', newline='') as stream:
                writer = csv.DictWriter(stream, FIELDS)
                writer.writeheader()
                writer.writerows(rows)
        generated = sorted(f'{cluster}.csv' for cluster in clusters)
        manifest = dict(tool=TOOL, schema=2, created_utc=datetime.now(timezone.utc).isoformat(),
                        script_sha256=digest(Path(__file__)), python=sys.version.split()[0],
                        input_sha256={str(p.resolve()): digest(p) for p in paths},
                        grouping=str(membership.resolve()) if membership else str(architecture.resolve())+' (cluster column)',
                        fields=FIELDS, clusters=len(clusters), counts=dict(counts), generated_files=generated,
                        heme_motif=dict(column='heme_motif_count', name='canonical CXXCH', regex=PATTERNS['cxxch'],
                                        counting='case-insensitive, non-overlapping matches',
                                        sources=SOURCES, implementation_sha256=digest(Path(__file__).with_name('protein_motifs.py'))),
                        output_sha256={name: digest(staging/name) for name in generated},
                        interpretation='Product/taxon from the saved best-reported NR hit; taxon is the final bracketed organism string, not a query taxonomic classification or lineage. Domains are unique selected names/accessions; repeats count once, no hits have an empty list. Heme counts are canonical CXXCH sequence matches, not measured heme binding/occupancy. FASTA IDs/validity are checked; no similarity/domain searches, alignments, or trees were run.')
        (staging/'export_manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')
        output.mkdir(exist_ok=True)
        for name in generated:
            os.replace(staging/name, output/name)
        for stale in set(previous.get('generated_files', []))-set(generated):
            (output/stale).unlink(missing_ok=True)
        os.replace(staging/'export_manifest.json', manifest_path)
    LOG.info('Exported %d proteins into %d CSVs: %s', counts['proteins'], len(clusters), output)
    return manifest


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--pipeline', type=Path, help='Existing protein_pipeline output; infers the three input paths')
    p.add_argument('--membership', type=Path, help='Existing MCL membership.tsv; needed for single-FASTA domain results')
    p.add_argument('--nr-annotations', type=Path, help='Existing annotate_clusters_nr.py annotations.tsv')
    p.add_argument('--domains', type=Path, help='Pfam/CDD output folder or protein_architectures.tsv')
    p.add_argument('--proteins', type=Path, help='Protein FASTA (.gz accepted) or FASTA folder; inferred from saved cluster/NR folders when possible')
    p.add_argument('-o', '--output', type=Path, help='Dedicated CSV folder; default: PIPELINE/cluster_csvs')
    p.add_argument('--force', action='store_true', help='Refresh a previously managed export; no analyses are rerun')
    args = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    try:
        if args.pipeline:
            if args.membership or args.nr_annotations or args.domains:
                raise ValueError('Use either --pipeline or the explicit input paths')
            args.membership = args.pipeline/'clustering/membership.tsv'
            args.nr_annotations = args.pipeline/'nr_annotated/annotations.tsv'
            args.domains = args.pipeline/'domains'
            args.output = args.output or args.pipeline/'cluster_csvs'
        if not args.nr_annotations or not args.domains or not args.output:
            raise ValueError('Supply --pipeline ROOT, or --nr-annotations FILE --domains ROOT --output FOLDER [--membership FILE]')
        export_csvs(args.membership, args.nr_annotations, args.domains, args.output, args.force, args.proteins)
    except (ValueError, OSError, KeyError) as exc:
        LOG.error('%s', exc)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
