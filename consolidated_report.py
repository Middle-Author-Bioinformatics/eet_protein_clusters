"""Join existing analysis products into one portable report with linked views."""
from collections import Counter, defaultdict
import copy
from html.parser import HTMLParser
import json
from pathlib import Path
import re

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


def generate(output, manifest=None):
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
    family_summary = io.read_tsv(sequence / 'cluster_summary.tsv')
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
        'hmms_built': sum(r['hmm_status'] == 'built_uncalibrated' for r in family_summary),
        'trees_inferred': sum(r['tree_status'] == 'fasttree_approximate_ml_unrooted' for r in family_summary),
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
    if atlas_ready:
        doc = describe_document(analysis / 'structure_atlas.html', output, rows)
        # Refresh functional labels from the current sequence report in the
        # embedded atlas without altering its measured scores or coordinates.
        atlas_rows = {r['protein_id']: r for r in doc['data']['proteins']}
        if set(atlas_rows) != set(annotations):
            raise ValueError('Atlas and sequence reports contain different protein IDs')
        for pid, annotation in annotations.items(): atlas_rows[pid].update(annotation)
        doc['data']['families'] = original['clusters']
        documents[doc['path']] = doc
        tabs['structures'] = doc['path']
    templates = {
        'evidence': (ROOT / 'cluster_evidence_viewer.html').read_text().replace('@@SCRIPT@@', (ROOT / 'cluster_evidence_viewer.js').read_text()),
        'network': (ROOT / 'network_viewer.html').read_text().replace('@@SCRIPT@@', (ROOT / 'network_viewer.js').read_text()),
        'atlas': (ROOT / 'atlas_template.html').read_text(),
    }
    content = {
        'summary': summary, 'proteins': rows, 'family_summary': family_summary,
        'documents': documents, 'tabs': tabs, 'templates': templates,
        'bridge': (ROOT / 'report_bridge.js').read_text(),
        'run': {k: manifest.get(k) for k in ['status', 'started_utc', 'completed_utc', 'current_stage', 'warnings', 'error', 'parameters']},
    }
    encoded = json.dumps(content, ensure_ascii=False, separators=(',', ':'), allow_nan=False).replace('<', '\\u003c').replace('&', '\\u0026').replace('\u2028', '\\u2028').replace('\u2029', '\\u2029')
    template = (ROOT / 'pipeline_viewer.html').read_text()
    io.atomic_text(output / 'index.html', template.replace('__PIPELINE_JSON__', encoded))
    return summary
