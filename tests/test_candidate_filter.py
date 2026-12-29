import gzip
import hashlib
import json

from Bio import SeqIO
import pytest

from filter_eet_candidates import decide, read_annotations, run_filter, main


def node(product='molecular chaperone DnaJ', domains=None, **extra):
    return dict(protein_id='a', cluster='family_1', top_nr_product=product,
                domains=domains if domains is not None else ['DnaJ [PF00226.36]'], **extra)


@pytest.mark.parametrize('product', ['excinuclease ABC subunit UvrA', 'excinuclease ABC subunit A',
                                     'Excinuclease ABC, A subunit', 'UvrABC system protein A'])
def test_uvra_requires_diagnostic_domain_not_generic_abc(product):
    assert decide('a', node(product, ['UvrA_DNA-bind [PF17755.6]']))['decision'].startswith('exclude')
    assert decide('a', node(product, ['ABC_tran [PF00005.33]']))['decision'] == 'retain_review'


def test_chaperone_requires_concordant_per_protein_evidence():
    assert decide('a', node())['decision'].startswith('exclude')
    assert decide('a', node('hypothetical protein', family_predicted_product='DnaJ'))['decision'] == 'retain_review'
    assert decide('a', node(domains=['zinc finger [PF00684.25]']))['decision'] == 'retain_review'
    assert decide('a', node('ABC transporter', ['UvrA_inter [PF17760.6]']))['decision'] == 'retain_review'


def test_eet_and_same_protein_surface_heme_protect_against_exclusion():
    assert decide('a', node(domains=['DnaJ', 'Cytochrom_C']))['decision'] == 'retain_eet_evidence'
    assert decide('a', node('DnaJ cytochrome fusion'))['decision'] == 'retain_eet_evidence'
    assert decide('a', node(domains=['DnaJ', 'SLH [PF00395.25]'], heme_motif_count=2))['decision'] == 'retain_eet_evidence'
    assert decide('a', node(domains='DnaJ; CW_binding_2 [PF04122.1]', heme_motif_count=1))['decision'] == 'retain_eet_evidence'
    # G5 alone is contextual evidence, not registered cell-wall binding.
    assert decide('a', node(domains=['DnaJ', 'G5'], heme_motif_count=3))['decision'].startswith('exclude')


def test_generic_zinc_and_unknowns_remain_for_review():
    assert decide('a', node('CHY zinc finger protein', ['zf-CHY [PF05495.17]']))['rule'] == 'zinc_domain_only'
    assert decide('a', None)['decision'] == 'retain_review'
    assert decide('a', node('hypothetical protein', ['DUF4379']))['decision'] == 'retain'


def test_dnaj_only_excludes_chaperone_and_retains_uvra_and_eet_evidence():
    uvra = node('excinuclease ABC subunit UvrA', ['UvrA_DNA-bind [PF17755.6]'])
    assert decide('a', uvra)['decision'] == 'exclude_alternative_function'
    assert decide('a', uvra, dnaj_only=True)['decision'] == 'retain'
    assert decide('a', node(), dnaj_only=True)['decision'] == 'exclude_alternative_function'
    assert decide('a', node(domains=['DnaJ', 'Cytochrom_C']), dnaj_only=True)['decision'] == 'retain_eet_evidence'
    assert decide('a', node('hypothetical protein'), dnaj_only=True)['decision'] == 'retain_review'


def test_dnaj_only_cli_exports_uvra_and_tracks_mode_for_resume(tmp_path):
    anno = tmp_path / 'annotations.json'
    anno.write_text(json.dumps({'nodes': [node(), node('excinuclease ABC subunit UvrA',
                            ['UvrA_inter [PF17760.6]']) | {'protein_id': 'b'}]}))
    fasta = tmp_path / 'input.faa'
    fasta.write_text('>a chaperone\nMKLA\n>b DNA repair\nMFSG\n')
    output = tmp_path / 'dnaj_filter'
    args = ['-a', str(anno), '-i', str(fasta), '-o', str(output)]
    assert main(args + ['--dnaj-only']) == 0
    summary = json.loads((output / 'filter_summary.json').read_text())
    assert summary['inputs']['dnaj_only'] is True
    assert summary['excluded_ids'] == ['a']
    assert [r.id for r in SeqIO.parse(output / 'retained.faa', 'fasta')] == ['b']
    assert main(args + ['--dnaj-only']) == 0
    assert main(args) == 2
    assert json.loads((output / 'filter_summary.json').read_text()) == summary


@pytest.mark.parametrize('block', ['report-data', 'structure-report-data', 'pipeline-data', None])
def test_supported_reports_and_json(tmp_path, block):
    data = {'nodes': [node()]}
    if block == 'structure-report-data':
        data = {'annotations': data, 'rows': []}
    if block == 'pipeline-data':
        data = {'proteins': [node()]}
    source = tmp_path / ('report.html' if block else 'annotations.json')
    source.write_text(f'<script type="application/json" id="{block}">{json.dumps(data)}</script>' if block else json.dumps(data))
    assert read_annotations(source)['a']['top_nr_product'] == 'molecular chaperone DnaJ'


def test_exports_partition_original_fasta_and_preserve_unknown_records(tmp_path):
    anno = tmp_path / 'annotations.json'
    anno.write_text(json.dumps({'nodes': [node(), node('zinc ribbon protein', ['DZR']) | {'protein_id': 'b'}]}))
    fasta = tmp_path / 'input.faa.gz'
    with gzip.open(fasta, 'wt') as stream:
        stream.write('>a original description\nMCCACH\n>b keep zinc\nMKLA\n>c missing annotation\nMFSG\n')
    output = tmp_path / 'filter'
    summary = run_filter(anno, output, fasta)
    assert summary['retained_proteins'] == 2 and summary['excluded_proteins'] == 1
    assert summary['annotation_ids_not_in_input'] == 0
    retained = list(SeqIO.parse(output / 'retained.faa', 'fasta'))
    assert [r.id for r in retained] == ['b', 'c']
    assert retained[1].description == 'c missing annotation' and str(retained[1].seq) == 'MFSG'
    assert [r.id for r in SeqIO.parse(output / 'excluded.faa', 'fasta')] == ['a']
    assert 'missing_annotation' in (output / 'filter_decisions.tsv').read_text()
    assert run_filter(anno, output, fasta) == summary
    anno.write_text(json.dumps({'nodes': [node('cytochrome c')]}))
    with pytest.raises(ValueError, match='empty filter output'):
        run_filter(anno, output, fasta)


def test_duplicate_ids_wrong_sequences_and_family_only_reports_fail_before_output(tmp_path):
    anno = tmp_path / 'annotations.json'
    anno.write_text(json.dumps({'nodes': [node(), node()]}))
    with pytest.raises(ValueError, match='duplicate'):
        run_filter(anno, tmp_path / 'out')
    anno.write_text(json.dumps({'nodes': [{'cluster': 'family_1'}]}))
    with pytest.raises(ValueError, match='protein ID'):
        run_filter(anno, tmp_path / 'out')
    anno.write_text(json.dumps({'nodes': [node(sequence_sha256=hashlib.sha256(b'MARK').hexdigest())]}))
    fasta = tmp_path / 'input.faa'
    fasta.write_text('>a\nMVK\n')
    with pytest.raises(ValueError, match='sequence differs'):
        run_filter(anno, tmp_path / 'out', fasta)
    assert not (tmp_path / 'out').exists()


def test_annotation_only_exports_ids_without_inventing_sequences(tmp_path):
    anno = tmp_path / 'annotations.json'
    anno.write_text(json.dumps({'nodes': [node()]}))
    summary = run_filter(anno, tmp_path / 'out')
    assert summary['excluded_ids'] == ['a']
    assert not (tmp_path / 'out/retained.faa').exists()
