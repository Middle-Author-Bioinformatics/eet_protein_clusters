"""Presentation changes must not change the scientific results being reported."""
import json
import os
from pathlib import Path

import pytest

from consolidated_report import main, payload
from report_presentation import scientific_overview


def recorded_data():
    rows=[]
    for pid,family,group,model in [('a1','a','g1','m1'),('a2','a','g2','m2'),
                                   ('a3','a','',''),('b1','b','g1','m1'),('b2','b','g1','m3'),('c1','c','','')]:
        rows.append(dict(protein_id=pid,sequence_cluster=family,structure_cluster=group,model_id=model,
                         retrieval_status='lookup_error_or_limit' if pid=='a3' else 'no_acceptable_structure' if not model else 'matched_homolog'))
    return dict(summary=dict(proteins=6,sequence_families=3,proteins_with_coordinates=4,proteins_without_coordinates=2,
                             unique_coordinate_models=3,structure_clusters=2,retrieved_exact=2,retrieved_homolog_or_partial=2,
                             esmfold_predictions=0,hmms_built=1,trees_inferred=1,structure_analysis_complete=True),
                proteins=rows,family_summary=[{'cluster':'a','hmm_status':'built_uncalibrated'}],
                documents={'atlas':dict(kind='atlas',path='atlas',data=dict(proteins=rows,models=[],edges=[],families=[],
                          features={'a1':{'domains':[dict(start=2,end=9)],'motifs':[]}},
                          metadata={'features':{'proteins_with_domain_positions':4}})),
                           'legacy':dict(kind='html',path='sequence/example.html',html='<p>Saved scientific evidence</p>')},
                tabs={'structures':'atlas','sequences':'sequence/report.html','families':'sequence/families.html',
                      'domains':'sequence/domains.html','profiles':'sequence/index.html'},
                templates={'evidence':'old','network':'old','atlas':'old'},bridge='original bridge',
                run={'status':'complete','parameters':{'structure_identity':95},'warnings':[]})


def test_overview_uses_observed_groups_and_qualifies_missing_structures():
    d=recorded_data();o=scientific_overview(d)
    assert o['singleton_families']==1 and o['largest_family']==3
    assert o['cross_family_structural_groups']==1
    assert o['sequence_families_with_multiple_structural_groups']==1
    assert '66.7%' in o['structure']
    assert 'Unresolved lookups or search limits account for 1' in o['coverage_note']
    assert 'does not establish structural novelty' in o['coverage_note']
    assert '4 proteins' in o['domains']


def test_restyle_preserves_all_scientific_payloads_and_embeds_font_offline(tmp_path):
    original=recorded_data();input_html=tmp_path/'old.html';output=tmp_path/'updated.html'
    input_html.write_text('<script id="pipeline-data" type="application/json">'+json.dumps(original)+'</script>')
    source_bytes=input_html.read_bytes()
    assert main(['--restyle',str(input_html),'-o',str(output)])==0
    assert input_html.read_bytes()==source_bytes
    text=output.read_text();updated=payload(text,'pipeline-data')
    for key in ['summary','proteins','family_summary','documents','tabs','run','bridge']:
        assert updated[key]==original[key],key
    assert 'data:font/woff2;base64,' in text
    assert 'SIL OPEN FONT LICENSE' in text
    assert 'id="academic-style"' in text
    assert '__REPORT_CSS__' not in text
    root=text.split('<script id="pipeline-data"',1)[0]
    assert root.count('role="tab"')==3
    assert 'id="methodsText"' in root and '__METHODS_HTML__' not in root
    assert 'data-tab="profiles"' not in root and 'data-tab="domains"' not in root
    assert updated['exports']['family_analysis']['rows']==3
    assert root.count('id="proteinPicker"')==1 and 'id="tableSearch"' not in root
    for phrase in ['Reading the analyses','Search and grouping settings','no web server','Run provenance']:
        assert phrase not in root
    for template in updated['templates'].values():
        assert 'academic-presentation' in template and 'MABCondensed' in template


def test_partial_results_do_not_claim_completed_structural_comparisons():
    d=recorded_data();d['summary']['structure_analysis_complete']=False
    overview=scientific_overview(d)
    assert 'incomplete' in overview['structure'] and '66.7%' not in overview['structure']


def test_every_tab_has_a_view_specific_key_and_hides_packaging_text(tmp_path):
    executable=os.environ.get('EET_BROWSER_EXECUTABLE')
    if not executable:
        if os.environ.get('REQUIRE_BROWSER_TESTS'):
            pytest.fail('EET_BROWSER_EXECUTABLE is required for CI browser tests')
        pytest.skip('Set EET_BROWSER_EXECUTABLE to run report navigation checks')
    from playwright.sync_api import sync_playwright
    from report_presentation import render_consolidated
    data=recorded_data()
    data['bridge']='/* no cross-view bridge needed for this navigation fixture */'
    filler='The main interactive views are embedded in this HTML and need no web server.'
    for path in data['tabs'].values():
        data['documents'][path]={'path':path,'kind':'html','html':'<!doctype html><html><head></head><body><h1>Scientific evidence</h1><p>'+filler+'</p></body></html>'}
    target=tmp_path/'report.html';target.write_text(render_consolidated(data))
    expected={'sequences':'thicker = higher amino-acid identity',
              'families':'more contributing protein pairs',
              'structures':'Width is constant'}
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=executable,headless=True,args=['--no-sandbox'])
        page=browser.new_page(offline=True,viewport={'width':1440,'height':1000})
        errors=[];page.on('pageerror',lambda error:errors.append(str(error)))
        page.goto(target.as_uri());page.wait_for_function('window.eetReport')
        assert page.locator('#methodsText').is_visible()
        assert page.locator('#figureKey').is_hidden()
        assert page.get_by_role('tab').count()==3
        assert page.get_by_role('tab',name='Family analyses').count()==0
        assert page.get_by_role('tab',name='Domain networks').count()==0
        for tab, phrase in expected.items():
            page.evaluate('(tab)=>eetReport.openTab(tab)',tab)
            page.wait_for_function('(tab)=>eetReport.active()===tab',arg=tab)
            assert page.locator('#figureKey').is_visible()
            assert phrase in page.locator('#figureKey').inner_text()
            assert page.locator('#figureKey').count()==1
            frame=page.frame_locator('iframe[data-tab="'+tab+'"]')
            frame.locator('p').first.wait_for(state='hidden')
        page.get_by_role('tab',name='Methods',exact=True).click()
        assert page.locator('#methodsText').is_visible()
        assert page.locator('#proteinSearch').is_hidden()
        with page.expect_download() as download:
            page.locator('#familyDownload').click()
        artifact=download.value
        assert artifact.suggested_filename=='family_analysis.csv'
        assert Path(artifact.path()).read_text(encoding='utf-8-sig').startswith('cluster,proteins,')
        assert errors==[]
        browser.close()
