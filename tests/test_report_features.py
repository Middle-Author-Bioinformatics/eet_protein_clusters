"""Saved-result assembly and biologically indexed features, without remote calls."""
import copy
import json
from pathlib import Path

import pytest

import consolidated_report as report
import protein_features as features
import structure_atlas as atlas
import structure_followup as io


def saved_results(tmp_path):
    sequence = tmp_path / 'DedupeGenes-families'
    analysis = tmp_path / 'structure_analysis'
    retrieval = tmp_path / 'protein_structures'
    for path in [sequence / 'domains', analysis, retrieval]:
        path.mkdir(parents=True)
    original = {'view': 'sequences', 'nodes': [{'protein_id': 'p', 'cluster': 'c', 'domains': ['Example']}],
                'clusters': [{'cluster': 'c'}]}
    source = sequence / 'cluster_report_sequences.html'
    source.write_text('<script id="report-data" type="application/json">' + json.dumps(original) + '</script>')
    (sequence / 'cluster_summary.tsv').write_text('cluster\tn_proteins\nc\t1\n')
    (sequence / 'domains/domain_hits.tsv').write_text('protein_id\taccession\tmodel_name\tstart\tend\tselected\np\tPF00001\tExample\t1\t5\tTrue\n')
    fasta = retrieval / 'queries.unique.faa'; fasta.write_text('>p\nCAACH\n')
    io.write_json(retrieval / 'run_config.json', {'min_identity': 90, 'min_query_cover': 91, 'min_target_cover': 92})
    io.write_json(analysis / 'workflow.json', {'retrieval_directory': str(retrieval), 'annotations_file': str(source)})
    rows = [{'protein_id': 'p', 'sequence_cluster': 'c', 'query_length': '5', 'sequence_sha256': io.sha256(b'CAACH'),
             'model_id': '', 'model_file': '', 'model_kind': 'no_structure', 'structure_cluster': '',
             'retrieval_status': 'no_acceptable_structure', 'cluster_status': 'no_structure', 'source': ''}]
    io.write_tsv(analysis / 'structure_clusters.tsv', rows)
    data = {'proteins': rows, 'models': [], 'edges': [], 'families': original['clusters'],
            'metadata': {'models': 0, 'cluster_settings': {'tm_score_threshold_query_normalized': .6, 'bidirectional_coverage': .85}}}
    io.atomic_text(analysis / 'structure_atlas.html', atlas.render_payload(data))
    return sequence, analysis, retrieval


def inventory(paths):
    return {str(f): io.file_hash(f) for root in paths for f in root.rglob('*') if f.is_file()}


def test_existing_results_no_searches_sources_unchanged_and_legacy_unknown_counts(tmp_path, monkeypatch):
    sequence, analysis, retrieval = saved_results(tmp_path)
    before = inventory([sequence, analysis, retrieval])
    def forbidden(*args, **kwargs):
        raise AssertionError('A report-only build must not execute an analysis')
    monkeypatch.setattr(atlas, 'search_models', forbidden)
    monkeypatch.setattr(atlas, 'layout_models', forbidden)
    output = tmp_path / 'combined_report'
    args = ['--sequence-results', str(sequence), '--structure-analysis', str(analysis), '-o', str(output)]
    assert report.main(args) == 0
    assert inventory([sequence, analysis, retrieval]) == before
    assert (output / 'sequence').resolve() == sequence
    data = report.payload((output / 'index.html').read_text(), 'pipeline-data')
    assert data['summary']['hmms_built'] is None and data['summary']['trees_inferred'] is None
    assert data['run']['parameters']['structure_identity'] == 90
    assert data['run']['parameters']['structural_coverage'] == .85
    assert 'min_identity' not in data['run']['parameters'], 'Unrecorded sequence thresholds must not be invented'
    d = data['documents'][data['tabs']['structures']]['data']
    assert d['features']['p']['motifs'][0]['label'] == 'CXXCH'
    assert d['features']['p']['domains'][0]['start'] == 1
    assert 'Expand model' in data['templates']['atlas'] and '__FEATURE_SCRIPT__' not in data['templates']['atlas']
    assert report.main(args) == 0
    assert inventory([sequence, analysis, retrieval]) == before


def test_saved_result_builder_rejects_unrelated_output_and_mismatched_ids(tmp_path):
    sequence, analysis, _ = saved_results(tmp_path)
    output = tmp_path / 'other'; output.mkdir(); (output / 'keep').write_text('user data')
    args = ['--sequence-results', str(sequence), '--structure-analysis', str(analysis), '-o', str(output)]
    assert report.main(args) == 2 and (output / 'keep').read_text() == 'user data'
    assert report.main(args[:-1] + [str(sequence)]) == 2
    source = sequence / 'cluster_report_sequences.html'
    source.write_text(source.read_text().replace('"protein_id": "p"', '"protein_id": "other"'))
    assert report.main(args[:-1] + [str(tmp_path / 'new')]) == 2
    assert not (tmp_path / 'new').exists()


def test_query_features_require_original_sequences_and_verify_hashes(tmp_path):
    sequence, analysis, retrieval = saved_results(tmp_path)
    data = report.payload((analysis / 'structure_atlas.html').read_text(), 'atlas-data')
    features.attach_features(data, analysis, sequence)
    assert data['features']['p']['motifs'][0]['start'] == 1
    (retrieval / 'queries.unique.faa').write_text('>p\nAAAAA\n')
    with pytest.raises(ValueError, match='differs from the prepared'):
        features.attach_features(data, analysis, sequence)
    (retrieval / 'queries.unique.faa').unlink()
    # A template sequence must never substitute for the original query motifs.
    data['models'] = [{'id': 'template', 'backbone': {'sequence': 'CAACH'}}]
    data['proteins'][0]['model_id'] = 'template'
    features.attach_features(data, analysis, sequence)
    assert not data['features']['p']['sequence_available']
    assert data['features']['p']['motifs'] == []
    assert data['features']['p']['mapping']['status'] == 'query_sequence_unavailable'


def test_exact_projection_gaps_substitutions_and_ambiguous_repeats():
    assert features.align_positions('CAACH', 'CAACH')['model_to_query'] == [1, 2, 3, 4, 5]
    mapped = features.align_positions('ACDEFGHIK', 'ACDEGHIK')
    assert mapped['model_to_query'] == [1, 2, 3, 4, 6, 7, 8, 9]
    changed = features.align_positions('ACDEFGHIK', 'ACDEYGHIK')
    assert changed['model_to_query'] == list(range(1, 10))
    assert 4 not in changed['identical']
    repeated = features.align_positions('AAAAAAAA', 'AAAAAAA')
    assert repeated['status'] == 'ambiguous_alignment' and not repeated['model_to_query']


def test_domain_selection_architecture_fallback_and_bounds(tmp_path):
    hits = tmp_path / 'hits.tsv'
    hits.write_text('protein_id\taccession\tmodel_name\tstart\tend\tselected\np\tPF1\tKept\t2\t5\tTrue\np\tPF2\tRejected\t1\t3\tFalse\n')
    assert [d['label'] for d in features.read_domains(hits, {'p': 10})['p']] == ['Kept']
    architecture = tmp_path / 'architecture.tsv'
    architecture.write_text('protein_id\tarchitecture\tarchitecture_names\np\tPF1@2-5;PF1@7-10\tKept (PF1)@2-5;Kept (PF1)@7-10\n')
    calls = features.read_domains(architecture, {'p': 10})['p']
    assert len(calls) == 2 and calls[1]['label'] == 'Kept' and calls[1]['end'] == 10
    with pytest.raises(ValueError, match='outside query'):
        features.read_domains(hits, {'p': 3})


def test_duplicate_query_ids_use_audited_representative_sequences(tmp_path):
    sequence, analysis, retrieval = saved_results(tmp_path)
    data = report.payload((analysis / 'structure_atlas.html').read_text(), 'atlas-data')
    row = dict(data['proteins'][0], protein_id='duplicate')
    data['proteins'].append(row)
    io.write_tsv(retrieval / 'input_audit.tsv', [{'query_id': 'duplicate', 'representative_query': 'p'}])
    features.attach_features(data, analysis, sequence)
    assert data['features']['duplicate']['sequence_available']
    assert data['features']['duplicate']['motifs'] == data['features']['p']['motifs']


def test_refresh_rejects_changed_coordinates_instead_of_reusing_old_scores(tmp_path):
    sequence, analysis, _ = saved_results(tmp_path)
    data = report.payload((analysis / 'structure_atlas.html').read_text(), 'atlas-data')
    chain = analysis / 'chains/template.pdb'; chain.parent.mkdir()
    chain.write_bytes((Path(__file__).with_name('fixtures') / '1crn.pdb').read_bytes())
    data['proteins'][0].update(model_id='Ttest', model_file='chains/template.pdb', cluster_status='clustered',
                                structure_cluster='SC000001', source='PDB')
    io.write_tsv(analysis / 'structure_clusters.tsv', data['proteins'])
    data['models'] = [dict(id='Ttest', file='chains/template.pdb', sha256=io.file_hash(chain))]
    (analysis / 'structure_atlas.html').write_text(atlas.render_payload(data))
    chain.write_text(chain.read_text() + 'REMARK modified after the search\n')
    with pytest.raises(ValueError, match='Coordinate file changed'):
        atlas.refresh_data(analysis, sequence)


def test_backbone_preserves_author_numbering_without_using_it_as_query_positions(tmp_path):
    original = Path(__file__).with_name('fixtures') / '1crn.pdb'
    target = tmp_path / 'renumbered.pdb'
    lines = []
    for line in original.read_text().splitlines(True):
        if line.startswith('ATOM'):
            n = int(line[22:26]); line = line[:22] + f'{n+100:4d}' + ('A' if n == 46 else ' ') + line[27:]
        lines.append(line)
    target.write_text(''.join(lines))
    backbone = atlas.read_backbone(target)
    assert backbone['residue_ids'][0] == '101' and backbone['residue_ids'][-1] == '146A'
    assert len(backbone['sequence']) == 46
    mapping = features.align_positions(backbone['sequence'], backbone['sequence'])
    assert mapping['model_to_query'][-1] == 46
