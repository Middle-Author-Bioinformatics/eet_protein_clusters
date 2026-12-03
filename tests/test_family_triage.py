import csv
import json
import os
from pathlib import Path

import pytest

from test_cluster_votes import row
from test_cluster_evidence_report import metric,payload
from family_triage import apply,read_decisions
import predict_cluster_annotations as llm


def test_focus_exclusion_unknown_and_other_redox_are_distinct():
    nodes=[metric([row('a','DnaJ chaperone',hemes=2,domains='DnaJ')]),
           metric([row('b','hypothetical protein',hemes=2,domains='DUF999')]),
           metric([row('c','cytochrome c nitrite reductase NrfA',hemes=4,domains='NrfA-like')]),
           metric([row('d',hemes=4,domains='SLH')])]
    for i,n in enumerate(nodes):n['cluster']='c'+str(i)
    apply(nodes,{})
    assert [n['screening_decision'] for n in nodes]==['unrelated_supported','unknown','alternative_redox','eet_candidate']
    assert [n['focus'] for n in nodes]==[False,True,False,True]
    assert nodes[0]['predicted_gene']=='modelGene' and nodes[0]['notes']=='Model note'


def test_heme_surface_and_cytochrome_guards_and_unknown_domains():
    n=metric([row('a','DnaJ chaperone',hemes=2,domains='DnaJ|SLH')])
    apply([n],{});assert n['focus'] and n['screening_decision']=='eet_candidate'
    n=metric([row('a','DnaJ chaperone',hemes=2)])
    apply([n],{});assert n['focus']  # incomplete support is review, not automatic exclusion


def test_mtra_gene_name_ambiguity_needs_redox_context():
    a=metric([row('a','DNA-binding response regulator MtrA',hemes=2,domains='Trans_reg_C')])
    assert a['group']!='eet_annotation'
    apply([a],{});assert a['screening_decision']=='unrelated_supported'
    b=metric([row('b','Decaheme cytochrome c MtrA',hemes=10)])
    assert b['group']=='eet_annotation'


def test_manual_decisions_are_audited_and_do_not_change_model_label(tmp_path):
    path=tmp_path/'review.csv';path.write_text('cluster,decision,reason\nc1,exclude,Reviewed alternative function\n')
    decisions=read_decisions(path,{'c1'})
    n=metric([row('a',hemes=2,domains='SLH')]);n['cluster']='c1'
    apply([n],decisions)
    assert n['decision_source']=='reviewer_override' and n['screening_decision']=='excluded_manual'
    assert n['predicted_product']=='Model product' and n['heme_surface_same_protein']==1
    path.write_text('cluster,decision,reason\nc1,exclude,\n')
    with pytest.raises(ValueError):read_decisions(path,{'c1'})
    path.write_text('cluster,decision,reason\nwrong,retain,Review\n')
    with pytest.raises(ValueError):read_decisions(path,{'c1'})


def sample(tmp_path):
    folder=tmp_path/'csv';folder.mkdir();out=tmp_path/'prediction.csv'
    groups={'a':[row('p1','DnaJ chaperone',hemes=2,domains='DnaJ')],
            'b':[row('p2','hypothetical protein',hemes=2)],
            'c':[row('p3','cytochrome c',hemes=3,domains='SLH')]}
    for cluster,rows in groups.items():
        with (folder/(cluster+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,llm.FIELDS);w.writeheader();w.writerows(dict(cluster=c,predicted_gene='modelGene',predicted_product='Model product',notes='Model note') for c in groups)
    return folder,out


def test_triage_exports_and_focused_membership_keep_every_source_record(tmp_path,monkeypatch):
    folder,out=sample(tmp_path)
    monkeypatch.setattr(llm,'call_api',lambda *a:pytest.fail('Report only must not call model'))
    assert llm.main(['--input',str(folder),'--output',str(out),'--report-only'])==0
    d=payload(out.with_suffix('.html'))
    assert d['default_view']=='all' and len(d['nodes'])==3
    assert sum(n['focus'] for n in d['nodes'])==2
    with out.with_name(out.stem+'_focus_membership.tsv').open() as f:focus=list(csv.DictReader(f,delimiter='\t'))
    assert {r['protein_id'] for r in focus}=={'p2','p3'}
    with out.with_name(out.stem+'_triage.csv').open() as f:assert len(list(csv.DictReader(f)))==3


def test_browser_focus_and_fixed_coordinates_across_filters(tmp_path):
    executable=os.environ.get('EET_BROWSER_EXECUTABLE')
    if not executable:
        if os.environ.get('REQUIRE_BROWSER_TESTS'):pytest.fail('Browser required')
        pytest.skip('Set EET_BROWSER_EXECUTABLE')
    from playwright.sync_api import sync_playwright
    folder,out=sample(tmp_path)
    other={'d':row('p4','cytochrome c nitrite reductase NrfA',hemes=4,domains='NrfA-like'),
           'e':row('p5','ABC transporter ATP-binding protein',hemes=2,domains='ABC_tran [PF00005]')}
    for cluster,protein in other.items():
        with (folder/(cluster+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,list(protein));w.writeheader();w.writerow(protein)
    with out.open('a',newline='') as f:
        csv.DictWriter(f,llm.FIELDS).writerows(dict(cluster=c,predicted_gene='modelGene',predicted_product='Model product',notes='') for c in other)
    assert llm.main(['--input',str(folder),'--output',str(out),'--report-only'])==0
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=executable,headless=True,args=['--no-sandbox'])
        page=browser.new_page(viewport={'width':1450,'height':1100},offline=True)
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(out.with_suffix('.html').as_uri());page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()')
        assert page.locator('#status').input_value()=='all'
        assert page.locator('#rows tr').count()==5
        page.locator('#status').select_option('heme_surface');assert page.locator('#rows tr').count()==1
        assert page.locator('#lock-layout').count()==0
        assert not page.locator('#display-options').evaluate('(el)=>el.open')
        assert page.locator('#status option').count()==4
        assert page.locator('#download-edges').count()==0
        before=page.evaluate('clusterEvidence.coordinates()')
        page.locator('#status').select_option('all');assert page.locator('#rows tr').count()==5
        page.locator('#status').select_option('unresolved');assert page.locator('#rows tr').count()==1
        page.locator('#status').select_option('known_other');assert page.locator('#rows tr').count()==1
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        assert page.evaluate('clusterEvidence.coordinates()')==before
        page.locator('#reset').click();assert page.locator('#rows tr').count()==5
        page.locator('#status').select_option('all')
        page.locator('#group-summary').click();page.locator('#group-clear').click()
        assert page.locator('#rows tr').count()==0
        page.locator('#group input[value="unresolved"]').check()
        assert page.locator('#rows tr').count()==1
        page.locator('#group input[value="cytochrome"]').check()
        assert page.locator('#rows tr').count()==2
        assert '2 selected' in page.locator('#group-summary').inner_text()
        page.locator('#surface-group').select_option('yes')
        assert page.locator('#rows tr').count()==1 and page.locator('#rows tr').get_attribute('data-cluster')=='c'
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        page.locator('#surface-group').select_option('no')
        assert page.locator('#rows tr').count()==1 and page.locator('#rows tr').get_attribute('data-cluster')=='b'
        page.locator('#surface-group').select_option('all')
        page.locator('#group-summary').click()
        page.locator('#rows tr[data-cluster="c"]').click()
        page.locator('#search').fill('hypothetical')
        assert page.locator('#details h2').inner_text()=='c'  # context selection stays available
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        assert 'Selection hidden' not in page.locator('#details').inner_text()
        page.locator('#reset').click()
        assert all(page.locator('#group input').nth(i).is_checked() for i in range(page.locator('#group input').count()))
        assert page.locator('#surface-group').input_value()=='all'
        assert page.evaluate('clusterEvidence.coordinates()')==before
        camera=page.evaluate('clusterEvidence.getCamera()')
        box=page.locator('canvas').bounding_box();point=page.evaluate('clusterEvidence.point("c")')
        page.mouse.move(box['x']+point['x'],box['y']+point['y']);page.mouse.down()
        page.mouse.move(box['x']+point['x']+30,box['y']+point['y']+20);page.mouse.up()
        assert page.evaluate('clusterEvidence.coordinates()')==before
        assert page.evaluate('clusterEvidence.getCamera()')!=camera
        page.locator('#reset').click()
        if os.environ.get('NETWORK_TEST_ARTIFACTS'):
            Path(os.environ['NETWORK_TEST_ARTIFACTS']).mkdir(exist_ok=True)
            page.screenshot(path=str(Path(os.environ['NETWORK_TEST_ARTIFACTS'])/'focused-family-triage.png'),full_page=True)
        assert not errors;browser.close()


def test_known_abc_transport_is_separate_review_not_unknown_or_automatic_exclusion():
    n=metric([row('a','ABC transporter ATP-binding protein',hemes=2,domains='ABC_tran [PF00005]')])
    apply([n],{});assert n['screening_decision']=='other_function_review' and not n['focus']
    n=metric([row('a','hypothetical protein',hemes=2,domains='ABC_tran [PF00005]')])
    apply([n],{});assert n['focus']  # domain alone is not a concordant functional resolution
    n=metric([row('a','ABC transporter ATP-binding protein',hemes=2,domains='ABC_tran [PF00005]|SLH')])
    apply([n],{});assert n['screening_decision']=='eet_candidate'
