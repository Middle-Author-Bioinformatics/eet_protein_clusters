"""Real small-data workflow; only remote coordinate delivery is preseeded offline."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import pyhmmer as ph
from Bio.PDB import MMCIFIO, PDBParser

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import eet_pipeline as pipeline
import nr_to_structures as retrieval
import annotate_clusters_nr as annotation
import structure_followup as followup
import structure_atlas as atlas
from consolidated_report import payload, main as combine_reports

FIXTURES = Path(__file__).with_name('fixtures')


def require_tools():
    if not all(shutil.which(n) for n in ['diamond', 'mcl', 'mcxload', 'mafft', 'foldseek']):
        pytest.skip('Real DIAMOND/MCL/MAFFT/Foldseek executables are required')
    if not (shutil.which('FastTree') or shutil.which('fasttree')):
        pytest.skip('FastTree is required')


def fixture(tmp_path):
    ubq = followup.pdb_info(FIXTURES / '1ubq.pdb')['sequence']
    crn = followup.pdb_info(FIXTURES / '1crn.pdb')['sequence']
    one = ubq[:12] + ('W' if ubq[12] != 'W' else 'A') + ubq[13:]
    # A query CXXCH motif projected onto a >95%-identical PDB template that
    # lacks these two cysteines: the UI must report template substitutions.
    one = list(one)
    histidine = ubq.index('H')
    one[histidine - 4] = one[histidine - 1] = 'C'
    one = ''.join(one)
    two = ubq[:30] + ('F' if ubq[30] != 'F' else 'A') + ubq[31:]
    fasta = tmp_path / 'proteins.faa'
    fasta.write_text(f'>#ubiq original header\n{ubq}*\n>ubiq:two\n{one}\n>ubiq(three)\n{two}\n'
                     f'>duplicate\n{ubq}\n>crambin\n{crn}\n>no_model\nM' + 'P' * 90 + '\n')
    target = tmp_path / 'nr.faa'
    target.write_text(f'>1UBQ_A Reference ubiquitin [Reference organism]\n{ubq}\n>1CRN_A Reference crambin [Reference plant]\n{crn}\n')
    db = tmp_path / 'nr.dmnd'
    subprocess.run(['diamond', 'makedb', '--in', str(target), '--db', str(db)], capture_output=True, check=True)
    hmmfile = tmp_path / 'domains.hmm'
    alphabet = ph.easel.Alphabet.amino()
    with hmmfile.open('wb') as handle:
        for name, sequences in [('Ubiquitin_test', [ubq, one, two]), ('Crambin_test', [crn, crn, crn])]:
            msa = ph.easel.TextMSA(name=name, sequences=[ph.easel.TextSequence(name=f's{i}', sequence=s) for i, s in enumerate(sequences)])
            hmm, _, _ = ph.plan7.Builder(alphabet, seed=42).build_msa(msa.digitize(alphabet), ph.plan7.Background(alphabet))
            hmm.accession = name + '.1'
            hmm.cutoffs.gathering = (10., 10.)
            hmm.write(handle)
    return ['-i', str(fasta), '-o', str(tmp_path / 'result'), '--nr-db', str(db), '--hmm', str(hmmfile), '-t', '2']


def seed_coordinates(output):
    """Use the same checked download-cache paths as the unmodified resolver."""
    cache = output / 'structures' / 'cache' / 'structures'
    cache.mkdir(parents=True, exist_ok=True)
    for code in ['1UBQ', '1CRN']:
        key = f'PDB:{code}:cif:https://files.rcsb.org/download/{code}.cif'
        destination = cache / (retrieval.digest(key.encode()) + '.cif')
        structure = PDBParser(QUIET=True).get_structure(code, str(FIXTURES / (code.lower() + '.pdb')))
        writer = MMCIFIO(); writer.set_structure(structure); writer.save(str(destination))


def run_complete(tmp_path, monkeypatch):
    require_tools()
    args = fixture(tmp_path)
    original = pipeline.run_child
    def child(name, command, output, manifest):
        if name == 'structure_retrieval': seed_coordinates(output)
        return original(name, command, output, manifest)
    monkeypatch.setattr(pipeline, 'run_child', child)
    assert pipeline.main(args) == 0
    return tmp_path / 'result', args


def test_optional_filter_rebuilds_all_analyses_from_retained_fasta(tmp_path, monkeypatch):
    require_tools()
    args = fixture(tmp_path)
    annotations = tmp_path / 'annotations.json'
    annotations.write_text(json.dumps({'nodes': [
        {'protein_id': 'no_model', 'top_nr_product': 'molecular chaperone DnaJ', 'domains': ['DnaJ [PF00226.36]']},
        {'protein_id': 'crambin', 'top_nr_product': 'excinuclease ABC subunit UvrA', 'domains': ['UvrA_inter [PF17760.6]']},
        {'protein_id': '#ubiq', 'top_nr_product': 'CHY zinc finger protein', 'domains': ['zf-CHY']}]}))
    args += ['--filter-annotations', str(annotations), '--dnaj-only']
    original = pipeline.run_child
    def child(name, command, output, manifest):
        if name == 'structure_retrieval': seed_coordinates(output)
        return original(name, command, output, manifest)
    monkeypatch.setattr(pipeline, 'run_child', child)
    assert pipeline.main(args) == 0
    output = tmp_path / 'result'
    manifest = followup.read_json(output / 'pipeline_manifest.json')
    assert manifest['candidate_filter']['input_proteins'] == 6
    assert manifest['candidate_filter']['excluded_ids'] == ['no_model']
    summary = followup.read_json(output / 'summary.json')
    assert summary['proteins'] == 5 and summary['sequence_families'] == 2
    assert {r['query_id'] for r in followup.read_tsv(output / 'structures/results.tsv')} == {
        '#ubiq', 'ubiq:two', 'ubiq(three)', 'duplicate', 'crambin'}
    data = payload((output / 'index.html').read_text(), 'pipeline-data')
    assert {r['protein_id'] for r in data['proteins']} == {
        '#ubiq', 'ubiq:two', 'ubiq(three)', 'duplicate', 'crambin'}
    assert data['run']['candidate_filter']['excluded_ids'] == ['no_model']
    assert data['run']['candidate_filter']['inputs']['dnaj_only'] is True
    assert 'Before clustering, 1 protein with concordant' in (output / 'index.html').read_text()
    combined = tmp_path / 'combined'
    assert combine_reports(['--sequence-results', str(output / 'sequence'),
                            '--structure-analysis', str(output / 'structure_analysis'), '-o', str(combined)]) == 0
    assert 'Before clustering, 1 protein with concordant' in (combined / 'index.html').read_text()
    assert pipeline.main(args) == 0
    assert pipeline.main(args[:-1]) == 2  # Cannot mix DnaJ-only and broader filtering.
    assert pipeline.main(args[:-3]) == 2  # Cannot mix filtered and unfiltered resume settings.


def test_real_pipeline_reuses_nr_and_keeps_every_protein_and_original_products(tmp_path, monkeypatch):
    output, args = run_complete(tmp_path, monkeypatch)
    summary = followup.read_json(output / 'summary.json')
    assert summary['proteins'] == 6 and summary['sequence_families'] == 3
    assert summary['proteins_with_coordinates'] == 5 and summary['proteins_without_coordinates'] == 1
    assert summary['unique_coordinate_models'] == summary['structure_clusters'] == 2
    assert summary['retrieved_exact'] == 3 and summary['retrieved_homolog_or_partial'] == 2
    assert summary['hmms_built'] == summary['trees_inferred'] == 1
    rows = {r['protein_id']: r for r in followup.read_tsv(output / 'protein_results.tsv')}
    assert set(rows) == {'#ubiq', 'ubiq:two', 'ubiq(three)', 'duplicate', 'crambin', 'no_model'}
    assert rows['#ubiq']['model_id'] == rows['duplicate']['model_id']
    assert not rows['no_model']['model_id'] and rows['no_model']['retrieval_status'] == 'no_nr_hit_passed_filters'
    assert rows['#ubiq']['top_nr_product'] == 'Reference ubiquitin'
    assert 'Ubiquitin_test' in rows['#ubiq']['domains']
    assert not (output / 'structures' / 'diamond_command.json').exists(), 'The NR search is shared, not executed twice'
    nr = followup.read_json(output / 'sequence/nr_annotated/manifest.json')
    assert nr['structure_hits']['fields'] == retrieval.FIELDS
    assert nr['search_definition']['outfmt'][-1] == 'sallseqid'
    data = payload((output / 'index.html').read_text(), 'pipeline-data')
    assert set(data['tabs']) == {'sequences', 'families', 'domains', 'profiles', 'structures'}
    assert data['documents'][data['tabs']['domains']]['data']['kind'] == 'domains'
    assert set(data['templates']) == {'evidence', 'network', 'atlas'}
    with (output / 'family_analysis.csv').open() as stream:
        exported_families = list(csv.DictReader(stream))
    assert len(exported_families) == summary['sequence_families']
    assert sum(int(row['proteins']) for row in exported_families) == summary['proteins']
    doc = data['documents'][data['tabs']['sequences']]
    node = next(n for n in doc['data']['nodes'] if n['protein_id'] == '#ubiq')
    assert node['structure_matches'][0]['source'] == 'PDB'
    assert node['structure_matches'][0]['match_type'] == 'identical_full_sequence'
    stamp = next((output / 'sequence/families').glob('*/profile.hmm'))
    old_time = stamp.stat().st_mtime_ns
    assert pipeline.main(args) == 0
    assert stamp.stat().st_mtime_ns == old_time
    assert followup.read_json(output / 'sequence/nr_annotated/manifest.json')['search_cache_reused']
    assert followup.read_json(output / 'structure_analysis/atlas_run.json')['search']['reused_search']
    original_atlas = output / 'structure_analysis/structure_atlas.html'
    before = followup.file_hash(original_atlas)
    with monkeypatch.context() as guarded:
        def forbidden(*args, **kwargs):
            raise AssertionError('Report assembly must not run an external analysis')
        guarded.setattr(subprocess, 'run', forbidden)
        assert combine_reports(['--sequence-results', str(output / 'sequence'), '--structure-analysis',
                                str(output / 'structure_analysis'), '-o', str(tmp_path / 'combined')]) == 0
    assert followup.file_hash(original_atlas) == before
    combined = payload((tmp_path / 'combined/index.html').read_text(), 'pipeline-data')
    d = combined['documents'][combined['tabs']['structures']]['data']
    assert d['features']['ubiq:two']['mapping']['status'] == 'aligned_template'
    assert any(m['motif'] == 'cxxch' for m in d['features']['ubiq:two']['motifs'])


def test_empty_structure_inventory_still_builds_searchable_atlas(tmp_path):
    annotations = {'nodes': [{'protein_id': 'p', 'cluster': 'c', 'domains': []}], 'clusters': [{'cluster': 'c'}]}
    followup.write_json(tmp_path / 'annotations_original.json', annotations)
    followup.write_json(tmp_path / 'prediction_jobs.json', [])
    followup.write_json(tmp_path / 'proteins.json', [{
        'protein_id': 'p', 'sequence_cluster': 'c', 'source': '', 'mean_plddt': '',
        'template_id': '', 'prediction_job': '', 'retrieval_status': 'lookup_error_or_limit'}])
    from types import SimpleNamespace
    followup.cluster(SimpleNamespace(output=str(tmp_path), min_plddt=0, tm_score=.5, coverage=.8))
    assert followup.read_tsv(tmp_path / 'structure_clusters.tsv')[0]['cluster_status'] == 'no_structure'
    assert atlas.main(['-i', str(tmp_path)]) == 0  # No Foldseek command is needed.
    data = payload((tmp_path / 'structure_atlas.html').read_text(), 'atlas-data')
    assert data['metadata']['models'] == 0 and data['proteins'][0]['protein_id'] == 'p'
    assert not data['metadata']['search']['performed']


def test_umap_only_embeds_measured_components():
    models = [{'id': f'T{i}'} for i in range(5)]
    edges = [{'left': 'T0', 'right': 'T1', 'score': .8}, {'left': 'T1', 'right': 'T2', 'score': .8},
             {'left': 'T2', 'right': 'T3', 'score': .8}, {'left': 'T3', 'right': 'T0', 'score': .8}]
    info = atlas.layout_models(models, edges, neighbors=3)
    assert info['UMAP_components'] == 1 and info['unlinked_models'] == 1
    assert all(m['layout_method'] == 'UMAP' for m in models[:4])
    assert models[4]['isolated']


def test_shared_nr_export_preserves_aliases_and_unusual_original_ids(tmp_path):
    import sqlite3
    from types import SimpleNamespace
    db = sqlite3.connect(':memory:')
    db.execute('CREATE TABLE queries(qid TEXT, protein_id TEXT)')
    db.execute('INSERT INTO queries VALUES (?,?)', ('q0001', '#original|protein'))
    raw = tmp_path / 'raw.tsv'
    raw.write_text('q0001\tWP_000001.1\t99\t8\t1\t8\t1\t8\t1e-20\t100\t8\t8\tReference title\tWP_000001.1;1UBQ_A\n')
    exported = tmp_path / 'structures.tsv'
    annotation.export_structure_hits(db, raw, exported)
    query = retrieval.Query('#original|protein', 'ACDEFGHI', '#original|protein', 1, '')
    hits = retrieval.parse_hits(exported, [query], {query.id: query.id}, SimpleNamespace(
        min_identity=95, min_query_cover=95, min_target_cover=95, evalue=1e-5, max_hits=100))
    assert hits[query.id][0].aliases == 'WP_000001.1;1UBQ_A'
    assert ('PDB', '1UBQ:A') in retrieval.mapping_pairs(hits[query.id][0])


def test_invalid_thresholds_and_existing_unowned_folder_are_preserved(tmp_path):
    require_tools()
    args = fixture(tmp_path)
    assert pipeline.main(args + ['--structure-identity', '101']) == 2
    output = tmp_path / 'result'; output.mkdir(); (output / 'user_data').write_text('keep')
    assert pipeline.main(args) == 2
    assert (output / 'user_data').read_text() == 'keep'


def test_one_file_report_navigation_and_protein_linking_in_browser(tmp_path, monkeypatch):
    executable = os.environ.get('EET_BROWSER_EXECUTABLE')
    if not executable:
        if os.environ.get('REQUIRE_BROWSER_TESTS'): pytest.fail('EET_BROWSER_EXECUTABLE is required')
        pytest.skip('Set EET_BROWSER_EXECUTABLE for actual browser interaction tests')
    from playwright.sync_api import sync_playwright, expect
    output, _ = run_complete(tmp_path, monkeypatch)
    combined = tmp_path / 'combined'
    assert combine_reports(['--sequence-results', str(output / 'sequence'), '--structure-analysis',
                            str(output / 'structure_analysis'), '-o', str(combined)]) == 0
    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=executable, headless=True, args=['--no-sandbox'])
        page = browser.new_page(viewport={'width': 1500, 'height': 1100}, offline=True)
        errors = []
        page.on('pageerror', lambda e: errors.append(str(e)))
        portable = tmp_path / 'portable'; portable.mkdir()
        shutil.copyfile(combined / 'index.html', portable / 'index.html')
        page.goto((portable / 'index.html').as_uri())
        page.wait_for_function('window.eetReport')
        page.wait_for_function('document.fonts.check("17px MABCondensed")')
        assert page.get_by_role('tab').count() == 3
        assert page.locator('#proteinPicker').count() == 1
        assert page.locator('#methodsText').is_visible()
        assert '6 protein sequences' in page.locator('#methodsText').inner_text()
        assert page.evaluate('eetReport.data.proteins.length') == 6
        assert page.get_by_role('tab', name='Domain networks').count() == 0
        assert page.get_by_role('tab', name='Family analyses').count() == 0
        page.get_by_role('tab', name='Sequence clusters', exact=True).click()
        page.locator('#proteinPicker').fill('#ubiq'); page.locator('#choose').click()
        page.locator('#showSequence').click()
        sequence = page.frame_locator('iframe[data-tab="sequences"]')
        expect(sequence.locator('#details h2')).to_have_text('#ubiq')
        assert 'PDB' in sequence.locator('#details').inner_text()
        page.evaluate("window.selectionEchoes=0; window.addEventListener('message', e => {if(e.data?.type==='eet-protein-selected')window.selectionEchoes++})")
        sequence.get_by_role('link', name='View 3D').click()
        structure = page.frame_locator('iframe[data-tab="structures"]')
        expect(structure.locator('#proteinTitle')).to_have_text('#ubiq')
        assert '76 residues' in structure.locator('#viewerLabel').inner_text()
        page.wait_for_timeout(150)
        assert page.evaluate('selectionEchoes') < 30, 'Linked selection must settle without a message feedback loop'
        assert not structure.locator('#structure-filter-options').evaluate('e => e.open')
        assert structure.locator('#featureList').is_hidden()
        initial = structure.locator('#viewer').bounding_box()
        structure.locator('#model-display-options').evaluate('e => { e.open=true }')
        structure.locator('#viewerHeight').evaluate("e => {e.value='600';e.dispatchEvent(new Event('input'))}")
        assert structure.locator('#viewer').bounding_box()['height'] > initial['height'] + 200
        structure.get_by_role('button', name='Expand model', exact=True).click()
        assert structure.locator('#viewer').bounding_box()['width'] > initial['width'] * 2
        structure.get_by_role('button', name='Restore model size', exact=True).click()
        structure.locator('#featureTrack [role="button"][aria-label^="domain:"]').first.click()
        selected = structure.locator('body').evaluate('() => window.structureAtlas.selectedFeature()')
        residues = structure.locator('body').evaluate('() => window.structureAtlas.highlighted()')
        assert residues and all(selected['start'] <= r['query_position'] <= selected['end'] for r in residues)
        page.evaluate("eetReport.chooseProtein('ubiq:two')")
        expect(structure.locator('#proteinTitle')).to_have_text('ubiq:two')
        structure.locator('#featureTrack [role="button"][aria-label^="motif: CXXCH,"]').first.click()
        expect(structure.locator('#featureSelection')).to_contain_text('2 template substitutions')
        assert len(structure.locator('body').evaluate('() => window.structureAtlas.highlighted()')) == 5
        structure.locator('#clearFeature').click()
        page.evaluate("eetReport.chooseProtein('#ubiq')")
        expect(structure.locator('#proteinTitle')).to_have_text('#ubiq')
        structure.locator('#aliases').select_option('duplicate')
        page.wait_for_function('eetReport.selected()==="duplicate"')
        with page.expect_download() as download:
            page.locator('#familyDownload').click()
        assert download.value.suggested_filename == 'family_analysis.csv'
        with Path(download.value.path()).open(encoding='utf-8-sig') as stream:
            downloaded = list(csv.DictReader(stream))
        assert len(downloaded) == 3 and sum(int(row['proteins']) for row in downloaded) == 6
        page.get_by_role('tab', name='Methods', exact=True).click()
        assert page.locator('#methodsText').is_visible()
        assert page.locator('#selectionbar').is_hidden()
        page.get_by_role('tab', name='Structure clusters', exact=True).click()
        page.locator('#proteinPicker').fill('no_model'); page.locator('#choose').click()
        expect(structure.locator('#proteinTitle')).to_have_text('no_model')
        assert structure.locator('#emptyViewer').is_visible()
        assert errors == []
        browser.close()
