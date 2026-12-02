"""Count labels exactly and keep same-protein surface evidence separate."""
import csv
import json

import pytest

from cluster_annotation_votes import assigned_gene, summarize, vote
import predict_cluster_annotations as llm
from test_csv_predictions import setup, argv, response
from test_csv_export import csv_rows


def row(pid, product='cytochrome c', gene='', hemes=0, domains=''):
    return dict(protein_id=pid, top_nr_product=product, top_nr_taxon='Bacterium',
                top_nr_gene=gene, heme_motif_count=hemes, domains=domains)


def test_most_frequent_observed_labels_win_without_semantic_rewriting():
    rows = [row('a', '  Putative CYTOCHROME c ', 'cccA'), row('b', 'putative cytochrome c', 'cccA'),
            row('c', 'ATPase', 'atpA'), row('d', 'No qualifying NR hit')]
    result = summarize(rows)
    assert result['product_vote']['count'] == result['gene_vote']['count'] == 2
    assert result['product_vote']['assigned'] == result['gene_vote']['assigned'] == 3
    assert result['annotation']['predicted_product'].casefold() == 'putative cytochrome c'
    assert result['annotation']['predicted_gene'] == 'cccA'
    assert result['annotation']['notes'] == 'product_vote=2/4; gene_vote=2/4'
    # The assigned generic label can be the actual mode; do not favor an informative minority.
    assert vote(['hypothetical protein']*3+['ATPase'], '')['label'] == 'hypothetical protein'


def test_gene_is_not_inferred_from_products_domains_or_query_ids():
    assert assigned_gene(row('rpoB', 'RNA polymerase beta subunit', domains='RNA_pol [PF04563]')) == ''
    assert assigned_gene(row('p', 'RNA polymerase beta subunit [gene=rpoB]')) == 'rpoB'
    assert summarize([row('p')])['annotation']['predicted_gene'] == 'unknown'
    item = row('p');item['gene_name'] = 'cccA'
    assert assigned_gene(item) == 'cccA'
    item['top_nr_gene'] = 'rpoB'
    with pytest.raises(ValueError, match='conflicting'):
        assigned_gene(item)


def test_ties_are_alphabetical_and_explicit():
    result = summarize([row('a', 'Product B', 'bbbB'), row('b', 'Product A', 'aaaA')])
    assert result['annotation']['predicted_gene'] == 'aaaA'
    assert result['annotation']['predicted_product'] == 'Product A'
    assert 'product_tie=2' in result['annotation']['notes'] and 'gene_tie=2' in result['annotation']['notes']


def test_same_protein_counts_not_cross_protein_and_g5_sortase_are_distinct():
    result = summarize([
        row('heme_only', hemes=3), row('surface_only', domains='SLH [PF00395.28]'),
        row('both', hemes=2, domains='SLH [pfam00395]|LysM [cd00118]|SLH [pfam00395]'),
        row('context', hemes=1, domains='G5 [PF07501.1]'),
        row('machinery', hemes=4, domains='Sortase [PF04203.4]')])
    hits = result['same_protein_evidence']
    assert [h['protein_id'] for h in hits['binding']] == ['both']
    assert [h['protein_id'] for h in hits['context']] == ['context']
    assert [h['protein_id'] for h in hits['machinery']] == ['machinery']
    assert hits['binding'][0]['domains'] == ['LysM [cd00118]', 'SLH [pfam00395]']
    assert 'heme+surface=1/5' in result['annotation']['notes']
    assert 'heme+G5_context=1/5' in result['annotation']['notes']
    assert 'heme+sortase=1/5' in result['annotation']['notes']
    assert 'PF01476' not in result['annotation']['notes']  # do not relabel a CDD hit as Pfam


def test_absent_motif_data_is_unavailable_not_a_positive_combination():
    item = row('p', domains='LysM [PF01476]');item.pop('heme_motif_count')
    summary = summarize([item])
    assert summary['same_protein_evidence']['binding'] == []
    assert 'heme_motifs=unavailable' in summary['annotation']['notes']


def test_local_only_reads_optional_gene_column_and_needs_no_api(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    (folder/'export_manifest.json').unlink()
    path = folder/'cluster_000001.csv'
    rows = csv_rows(path)
    for r in rows:
        r['top_nr_gene'] = 'cccA'
        r['top_nr_product'] = 'Multiheme cytochrome c'
        r['domains'] = 'SLH [PF00395.25]'
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, list(rows[0]));writer.writeheader();writer.writerows(rows)
    monkeypatch.delenv('OPENAI_API_KEY', raising=False)
    monkeypatch.setattr(llm, 'call_api', lambda *a: pytest.fail('Local vote must not call the API'))
    assert llm.main(argv(folder, output)+['--local-only', '--max-evidence-chars', '1000']) == 0
    result = csv_rows(output)[0]
    assert result['predicted_gene'] == 'cccA' and result['predicted_product'] == 'Multiheme cytochrome c'
    assert result['notes'] == 'product_vote=2/2; gene_vote=2/2; heme+surface=2/2 (SLH [PF00395.25])'
    work = output.with_name('predictions_work')
    manifest = json.loads((work/'manifest.json').read_text())
    assert manifest['api_requests'] == 0
    assert all(r['status'] == 'local_vote' for r in manifest['clusters'].values())
    assert not list(work.glob('*.request.json'))


def test_model_editorialization_cannot_override_observed_votes_or_notes(tmp_path, monkeypatch):
    folder, output = setup(tmp_path)
    monkeypatch.setenv('OPENAI_API_KEY', 'test-key')
    model = dict(predicted_gene='inventedA', predicted_product='Broad family synthesized by model',
                 notes='This supports a broad multiheme cytochrome c family assignment, but not a more specific cytochrome subtype or function.')
    monkeypatch.setattr(llm, 'call_api', lambda *a: response(model))
    assert llm.main(argv(folder, output)) == 0
    first = csv_rows(output)[0]
    assert first['predicted_gene'] == 'unknown'
    assert first['predicted_product'] == 'ferredoxin [2Fe-2S]'
    assert first['notes'] == 'product_vote=1/2; gene_vote=0/2; product_tie=2'
    assert 'supports' not in output.read_text() and 'specific cytochrome' not in output.read_text()
    assert llm.main(argv(folder, output)+['--resume']) == 0
    assert csv_rows(output)[0] == first
