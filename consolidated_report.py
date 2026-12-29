"""Join existing analysis products into one portable report with linked views."""
from collections import Counter, defaultdict
import argparse
import copy
from datetime import datetime, timezone
import fcntl
from html import escape
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import re
import sys

import structure_followup as io

ROOT = Path(__file__).resolve().parent


class DataBlock(HTMLParser):
    def __init__(self, identifier):
        super().__init__(convert_charrefs=False)
        self.identifier, self.active, self.parts = identifier, False, []

    def handle_starttag(self, tag, attrs):
        if tag == 'script': self.active = dict(attrs).get('id') == self.identifier

    def handle_endtag(self, tag):
        if tag == 'script': self.active = False

    def handle_data(self, value):
        if self.active: self.parts.append(value)


def payload(text, identifier):
    parser = DataBlock(identifier)
    parser.feed(text)
    return json.loads(''.join(parser.parts)) if parser.parts else None


def structure_match(row):
    if not row.get('model_id'):
        return None
    kind = row.get('model_kind')
    return {
        'protein_id': row['protein_id'], 'source': row.get('source', ''),
        'structure_id': row.get('structure_id', ''),
        'pdb_id': row.get('structure_id', '') if row.get('source') == 'PDB' else '',
        'uniprot_id': row.get('uniprot_id', ''), 'chains': row.get('chain', ''),
        'model_id': row['model_id'], 'model_file': '../structure_analysis/' + row['model_file'],
        'match_type': 'predicted_query' if row.get('source') == 'ESMFold' else (
            'identical_full_sequence' if kind == 'retrieved_exact' else 'homolog_template'),
        'sequence_identity': float(row.get('structure_identity') or 0) / 100,
        'query_coverage': float(row.get('structure_query_coverage') or 0) / 100,
        'mean_plddt': row.get('mean_plddt', ''),
    }


def enriched(data, proteins):
    data = copy.deepcopy(data)
    groups = defaultdict(list)
    for row in proteins:
        groups[row.get('sequence_cluster')].append(row)
    by_id = {r['protein_id']: r for r in proteins}
    families = data.get('clusters', []) if data.get('view') == 'sequences' else data.get('nodes', [])
    for family in families:
        rows = groups.get(family['cluster'], [])
        matches = [m for r in rows if (m := structure_match(r))]
        family.update(
            structure_assessed_proteins=sum(r.get('retrieval_status') not in (None, '', 'pending', 'not_assessed') for r in rows),
            structure_identical_proteins=sum(m['match_type'] == 'identical_full_sequence' for m in matches),
            structure_template_proteins=sum(m['match_type'] == 'homolog_template' for m in matches),
            structure_predicted_proteins=sum(m['match_type'] == 'predicted_query' for m in matches),
            structure_error_proteins=sum(r.get('retrieval_status') == 'lookup_error_or_limit' for r in rows),
            structure_matches=matches[:20], structure_matches_truncated=len(matches) > 20)
    if data.get('view') == 'sequences':
        for node in data['nodes']:
            row = by_id[node['protein_id']]
            match = structure_match(row)
            node['structure_matches'] = [match] if match else []
            node['structure_lookup_status'] = [row.get('model_kind') if match else row.get('retrieval_status') or 'not_assessed']
    data['limitations'] = [
        'Protein FASTA/annotation tables do not add genomic neighborhoods, secretion/localization predictions, query-organism taxonomy or organism-level EET capability.'
        if 'Protein CSVs do not provide' in s else s for s in data.get('limitations', [])]
    data['limitations'].append('Imported structures retain experimental, AlphaFold and ESMFold provenance. Homolog templates are not predictions of differing query sequences. Structures and motif counts do not establish EET function or heme occupancy.')
    return data


def describe_document(path, root, protein_rows):
    text = path.read_text(encoding='utf-8')
    descriptor = {'path': path.relative_to(root).as_posix()}
    data = payload(text, 'report-data')
    if data is not None:
        descriptor.update(kind='evidence', data=enriched(data, protein_rows))
        return descriptor
    data = payload(text, 'network-data')
    if data is not None:
        nav = re.search(r'<nav\b[^>]*>(.*?)</nav>', text, re.S | re.I)
        descriptor.update(kind='network', data=data, downloads=nav.group(1) if nav else '')
        return descriptor
    data = payload(text, 'atlas-data')
    if data is not None:
        descriptor.update(kind='atlas', data=data)
        return descriptor
    descriptor.update(kind='html', html=text)
    return descriptor


def generate(output, manifest=None, *, atlas_data=None):
    output = Path(output).resolve()
    manifest = manifest or io.read_json(output / 'pipeline_manifest.json')
    sequence = output / 'sequence'
    original, annotations = io.read_annotations(sequence / 'cluster_report_sequences.html')
    stages = manifest.get('stages', {})
    clustered = stages.get('structure_clustering', {}).get('status') == 'complete'
    atlas_ready = stages.get('structure_atlas', {}).get('status') == 'complete'
    analysis = output / 'structure_analysis'
    rows = io.read_tsv(analysis / 'structure_clusters.tsv') if clustered else []
    if rows:
        by_id = {r['protein_id']: r for r in rows}
        if len(by_id) != len(rows) or set(by_id) != set(annotations):
            raise ValueError('Sequence and structure results must cover exactly the same original protein IDs')
        for pid, annotation in annotations.items():
            if by_id[pid].get('sequence_cluster') != annotation['sequence_cluster']:
                raise ValueError(f'Sequence-family mismatch for {pid}')
            by_id[pid].update(annotation)
        rows = list(by_id.values())
    else:
        rows = [{**a, 'model_id': '', 'model_file': '', 'model_kind': 'not_assessed',
                 'retrieval_status': 'not_assessed', 'structure_cluster': '', 'source': ''}
                for a in annotations.values()]
    io.write_tsv(output / 'protein_results.tsv', rows)
    summary_path = sequence / 'cluster_summary.tsv'
    family_summary = io.read_tsv(summary_path) if summary_path.is_file() else []
    available = [r for r in rows if r.get('model_id')]
    summary = {
        'proteins': len(rows), 'sequence_families': len(original['clusters']),
        'proteins_with_coordinates': len(available),
        'unique_coordinate_models': len({r['model_id'] for r in available}),
        'structure_clusters': len({r['structure_cluster'] for r in rows if r.get('structure_cluster')}),
        'proteins_without_coordinates': len(rows) - len(available),
        'retrieved_exact': sum(r.get('model_kind') == 'retrieved_exact' for r in rows),
        'retrieved_homolog_or_partial': sum(r.get('model_kind') == 'retrieved_homolog_or_partial' for r in rows),
        'esmfold_predictions': sum(r.get('source') == 'ESMFold' for r in rows),
        'hmms_built': sum(r.get('hmm_status') == 'built_uncalibrated' for r in family_summary) if family_summary and all('hmm_status' in r for r in family_summary) else None,
        'trees_inferred': sum(r.get('tree_status') == 'fasttree_approximate_ml_unrooted' for r in family_summary) if family_summary and all('tree_status' in r for r in family_summary) else None,
        'retrieval_status': dict(Counter(r.get('retrieval_status', 'not_assessed') for r in rows)),
        'structure_analysis_complete': atlas_ready,
    }
    crosswalk = Counter((r['sequence_cluster'], r.get('structure_cluster', '')) for r in rows)
    io.write_tsv(output / 'cluster_crosswalk.tsv', [
        {'sequence_cluster': seq, 'structure_cluster': struct, 'proteins': n}
        for (seq, struct), n in sorted(crosswalk.items())], ['sequence_cluster', 'structure_cluster', 'proteins'])
    io.write_json(output / 'summary.json', summary)
    documents = {}
    for path in sorted(sequence.rglob('*.html')):
        relative = path.relative_to(sequence)
        if path.resolve().is_relative_to(sequence.resolve()) and (len(relative.parts) == 1 or relative.parts[0] in {'clustering', 'domains', 'families'}):
            doc = describe_document(path, output, rows)
            documents[doc['path']] = doc
    tabs = {
        'sequences': 'sequence/cluster_report_sequences.html',
        'families': 'sequence/cluster_report.html',
        'domains': 'sequence/domains/all_domains_network.html',
        'profiles': 'sequence/index.html',
    }
    if tabs['domains'] not in documents:
        tabs['domains'] = 'sequence/domains/index.html'
    for tab, path in tabs.items():
        if path not in documents:
            documents[path] = dict(path=path, kind='html', html='<!doctype html><meta charset="utf-8"><p style="font:16px system-ui;padding:30px">No saved ' + escape(tab) + ' overview was found in these sequence results. Existing files remain in the original results folder.</p>')
    if atlas_ready:
        doc = (dict(path='structure_analysis/structure_atlas.html', kind='atlas', data=copy.deepcopy(atlas_data))
               if atlas_data is not None else describe_document(analysis / 'structure_atlas.html', output, rows))
        # Refresh functional labels from the current sequence report in the
        # embedded atlas without altering its measured scores or coordinates.
        atlas_rows = {r['protein_id']: r for r in doc['data']['proteins']}
        if set(atlas_rows) != set(annotations):
            raise ValueError('Atlas and sequence reports contain different protein IDs')
        for pid, annotation in annotations.items(): atlas_rows[pid].update(annotation)
        doc['data']['families'] = original['clusters']
        documents[doc['path']] = doc
        tabs['structures'] = doc['path']
    from report_presentation import viewer_template, render_consolidated
    templates = {kind: viewer_template(kind) for kind in ['evidence', 'network', 'atlas']}
    content = {
        'summary': summary, 'proteins': rows, 'family_summary': family_summary,
        'documents': documents, 'tabs': tabs, 'templates': templates,
        'bridge': (ROOT / 'report_bridge.js').read_text(),
        'run': {k: manifest.get(k) for k in ['status', 'started_utc', 'completed_utc', 'current_stage', 'warnings', 'error', 'parameters']},
    }
    if manifest.get('candidate_filter'):
        content['run']['candidate_filter'] = manifest['candidate_filter']
    io.atomic_text(output / 'index.html', render_consolidated(content))
    io.atomic_text(output / 'family_analysis.csv', content['exports']['family_analysis']['csv'])
    return summary


def existing_results(args):
    """Build a separate report using saved inputs, without rerunning analyses."""
    from structure_atlas import refresh_data
    sequence, analysis, output = args.sequence_results.resolve(), args.structure_analysis.resolve(), args.output.resolve()
    for source in [sequence, analysis]:
        if not source.is_dir():
            raise ValueError(f'Result folder not found: {source}')
        if source == output or source in output.parents or output in source.parents:
            raise ValueError('Choose a report folder separate from both source result folders')
    if not (sequence / 'cluster_report_sequences.html').is_file():
        raise ValueError(f'Missing sequence annotation report in {sequence}')
    data = refresh_data(analysis, sequence, args.fasta, args.domains)
    _, annotations = io.read_annotations(sequence / 'cluster_report_sequences.html')
    if set(annotations) != {r['protein_id'] for r in data['proteins']}:
        raise ValueError('Sequence and structure results must contain exactly the same original protein IDs')
    for row in data['proteins']:
        if row.get('sequence_cluster') != annotations[row['protein_id']]['sequence_cluster']:
            raise ValueError(f'Sequence-family mismatch for {row["protein_id"]}')
    sources = {'sequence_results': str(sequence), 'structure_analysis': str(analysis)}
    owner = output / 'pipeline_manifest.json'
    if output.exists() and any(output.iterdir()):
        old = io.read_json(owner) if owner.is_file() else {}
        if old.get('workflow') != 'eet_consolidated_existing_results' or old.get('sources') != sources:
            raise ValueError('Choose an empty report folder, or the same report folder for these source results')
    output.mkdir(parents=True, exist_ok=True)
    with (output / '.report.lock').open('a') as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError('Another report build is using this output folder') from exc
        for name, source in [('sequence', sequence), ('structure_analysis', analysis)]:
            link = output / name
            if link.is_symlink():
                if link.resolve() != source:
                    raise ValueError(f'Existing download link points to a different result folder: {link}')
            elif link.exists():
                raise ValueError(f'Refusing to replace existing files: {link}')
            else:
                link.symlink_to(os.path.relpath(source, output), target_is_directory=True)
        # Rewrite only embedded download paths; the original atlas and results
        # remain untouched, including its scores, coordinates and UMAP layout.
        for row in data['proteins']:
            original = row.get('original_structure_file')
            if original:
                row['original_structure_file'] = os.path.relpath((analysis / original).resolve(), output / 'structure_analysis')
        params = {'imported_results': True}
        for candidate in [sequence / 'manifest.json', sequence / 'clustering/manifest.json']:
            if candidate.is_file():
                saved = io.read_json(candidate).get('parameters', {})
                for key in ['inflation', 'min_identity', 'min_coverage']:
                    if key in saved and key not in params:
                        params[key] = saved[key]
        workflow_file = analysis / 'workflow.json'
        retrieval_config = None
        if workflow_file.is_file():
            workflow = io.read_json(workflow_file)
            retrieval_config = Path(workflow['retrieval_directory']) / 'run_config.json'
            if retrieval_config.is_file():
                saved = io.read_json(retrieval_config)
                params.update(structure_identity=saved.get('min_identity'),
                              structure_query_coverage=saved.get('min_query_cover'),
                              structure_chain_coverage=saved.get('min_target_cover'))
        cluster_settings = data['metadata'].get('cluster_settings', {})
        params.update(tm_score=cluster_settings.get('tm_score_threshold_query_normalized'),
                      structural_coverage=cluster_settings.get('bidirectional_coverage'))
        manifest = dict(workflow='eet_consolidated_existing_results', sources=sources,
                        started_utc=datetime.now(timezone.utc).isoformat(), status='complete',
                        parameters=params, warnings=[],
                        stages={stage: dict(status='complete', imported=True) for stage in ['structure_clustering', 'structure_atlas']},
                        source_sha256={name: io.file_hash(path) for name, path in [
                            ('sequence_report', sequence / 'cluster_report_sequences.html'),
                            ('structure_membership', analysis / 'structure_clusters.tsv'),
                            ('saved_atlas', analysis / 'structure_atlas.html')]},
                        features=data['metadata']['features'])
        # Preserve screening provenance when combining a native filtered run.
        native = sequence.parent / 'pipeline_manifest.json'
        retained_ids = sequence.parent / 'candidate_filter/retained_ids.txt'
        if sequence.name == 'sequence' and native.is_file() and retained_ids.is_file():
            saved = io.read_json(native)
            selection = saved.get('candidate_filter')
            if saved.get('workflow') == 'eet_sequence_structures' and selection:
                if set(retained_ids.read_text().splitlines()) != set(annotations):
                    raise ValueError('Candidate-filter provenance does not match the supplied sequence results')
                manifest['candidate_filter'] = selection
        if not manifest['features']['domain_table']:
            manifest['warnings'].append('No saved domain-position table was found. Domain names remain available; use --domains to supply domain_hits.tsv or protein_architectures.tsv.')
        if manifest['features']['proteins_with_query_sequence'] < len(data['proteins']):
            manifest['warnings'].append('Some query sequences are unavailable; their motif positions and 3D feature projections are not inferred from homolog templates. Supply the original --fasta if needed.')
        manifest['completed_utc'] = datetime.now(timezone.utc).isoformat()
        result = generate(output, manifest, atlas_data=data)
        if result['hmms_built'] is None or result['trees_inferred'] is None:
            manifest['warnings'].append('HMM/tree completion counts were not recorded in the saved sequence summary; the report displays them as unknown.')
            generate(output, manifest, atlas_data=data)
        io.write_json(owner, manifest)
    return output / 'index.html'


def main(argv=None):
    parser = argparse.ArgumentParser(description='Combine saved results, or refresh the presentation of an existing consolidated HTML. No searches or predictions are run.')
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--sequence-results', type=Path)
    mode.add_argument('--restyle', type=Path, help='Existing consolidated HTML; update its presentation using its embedded results')
    parser.add_argument('--structure-analysis', type=Path)
    parser.add_argument('-o', '--output', type=Path, required=True, help='Report folder for saved-result inputs, or HTML filename with --restyle')
    parser.add_argument('--domains', type=Path, help='Saved domain hit/architecture table, if outside the sequence-results folder')
    parser.add_argument('--fasta', type=Path, help='Original query FASTA if the stored retrieval FASTA is unavailable')
    args = parser.parse_args(argv)
    if args.restyle and any([args.structure_analysis, args.domains, args.fasta]):
        parser.error('--structure-analysis, --domains and --fasta are used with --sequence-results')
    if args.sequence_results and not args.structure_analysis:
        parser.error('--sequence-results requires --structure-analysis')
    try:
        if args.restyle:
            from report_presentation import restyle_report
            print(f'Updated {restyle_report(args.restyle, args.output)}; embedded scientific results retained.')
        else:
            print(f'Created {existing_results(args)}; no searches, clustering, UMAP layouts or predictions were rerun.')
    except (ValueError, OSError, KeyError, ImportError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
