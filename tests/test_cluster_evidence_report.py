"""Scientific distinctions, saved-graph aggregation and no-cost report refresh."""
import copy
import csv
import json
import os
from pathlib import Path
import sqlite3
import sys

import pytest

import cluster_evidence_report as report
import predict_cluster_annotations as llm
from test_cluster_votes import row
from test_csv_predictions import setup, argv, response


def metric(rows, rules=None):
    return report.metrics(dict(cluster='c1', proteins=rows),
        dict(predicted_gene='modelGene', predicted_product='Model product', notes='Model note'),
        rules or report.rules_from()[0])


def test_same_protein_vs_cluster_members_and_sortase_g5_separate():
    r=metric([row('a', hemes=4),row('b', hemes=0, domains='SLH [PF00395.29]'),
              row('c', hemes=2, domains='G5 [pfam07501]|Sortase [PF04203]')])
    assert r['surface_domain']=='Yes' and r['surface_proteins']==1
    assert r['heme_surface_same_protein']==0
    assert r['g5_context_proteins']==r['sortase_machinery_proteins']==1
    assert r['candidate_status']!='prioritize_surface_heme'
    assert r['heme_motifs_median']==2 and r['heme_motifs_min']==0 and r['heme_motifs_max']==4
    x=metric([row('a', hemes=4,domains='LysM [cd00118]|LysM [cd00118]')])
    assert x['heme_surface_same_protein']==1 and x['candidate_status']=='prioritize_surface_heme'
    assert x['domains'][0]['proteins']==1


def test_missing_counts_unknown_not_no_or_zero_and_no_deprioritization():
    r=row('a','Chaperone DnaJ',domains='DnaJ [PF00226]');r.pop('heme_motif_count')
    x=metric([r]);assert x['heme_protein']=='Unavailable'
    assert x['heme_motifs_median'] is None and x['heme_surface_same_protein'] is None
    assert x['candidate_status']!='deprioritized_alternative'


def test_deprioritize_needs_concordant_known_alternative_and_no_positive_override():
    x=metric([row('a','Chaperone DnaJ',hemes=2,domains='DnaJ [PF00226]')])
    assert x['candidate_status']=='deprioritized_alternative'
    assert x['predicted_gene']=='modelGene' and x['notes']=='Model note'
    assert metric([row('a','Chaperone DnaJ',hemes=2)])['candidate_status']!='deprioritized_alternative'
    assert metric([row('a','hypothetical protein',hemes=2,domains='DnaJ [PF00226]')])['candidate_status']!='deprioritized_alternative'
    for domain in ['SLH [PF00395]','Cytochrom_C [PF00034]']:
        assert metric([row('a','Chaperone DnaJ',hemes=2,domains='DnaJ [PF00226]|'+domain)])['candidate_status']!='deprioritized_alternative'
    # Motifs alone do not overwrite concordant housekeeping annotation.
    assert x['heme_protein']=='Yes'


def test_alternative_redox_not_excluded_unresolved_not_lost_and_conflicts_count():
    x=metric([row('a','cytochrome c nitrite reductase NrfA',hemes=4,domains='NrfA-like [cd00548]')])
    assert x['group']=='nitrogen_redox' and x['candidate_status']=='review_alternative_redox'
    assert metric([row('a','hypothetical protein',hemes=2,domains='DUF123 [PF12345]')])['candidate_status']=='retain_unresolved'
    x=metric([row('a','DnaJ chaperone',domains='NrfA-like [cd00548]')])
    assert x['group']=='mixed' and x['candidate_status']=='retain_unresolved'
    x=metric([row('a','DnaJ chaperone',domains='DnaJ'),row('b','nitrite reductase',domains='NrfA')])
    assert x['group']=='mixed'


def test_cluster_denominator_and_prevalence_use_all_members():
    rows=[row(str(i),'DnaJ chaperone',domains='DnaJ') for i in range(7)]+[row(str(i),'No qualifying NR hit') for i in range(7,10)]
    x=metric(rows)
    assert x['group']=='mixed' and x['candidate_status']!='deprioritized_alternative'
    assert x['domains'][0]['fraction']==.7
    assert '7/10' in x['prevalent_domains']


def test_custom_surface_rule_and_thresholds(tmp_path):
    rules,_=report.rules_from()
    rules['surface_models']['cd12345']=dict(name='New binding domain',category='binding',aliases=['new_binding'])
    x=metric([row('a',hemes=2,domains='Other name [cd12345]')],rules)
    assert x['candidate_status']=='prioritize_surface_heme'
    rules['category_min_fraction']=float('nan')
    path=tmp_path/'rules.json';path.write_text(json.dumps(rules))
    with pytest.raises(ValueError,match='Invalid report rule'):report.rules_from(path)


def graph(tmp_path):
    root=tmp_path/'clustering';(root/'work').mkdir(parents=True)
    with sqlite3.connect(root/'work/proteins.sqlite') as db:
        db.executescript('''CREATE TABLE proteins(n INTEGER PRIMARY KEY,original TEXT);
            CREATE TABLE membership(n INTEGER PRIMARY KEY,cluster TEXT);
            CREATE TABLE edges(a INTEGER,b INTEGER,identity_percent REAL,coverage_a REAL,coverage_b REAL);''')
        db.executemany('INSERT INTO proteins VALUES(?,?)',[(1,'a'),(2,'b'),(3,'c'),(4,'d'),(5,'isolate')])
        db.executemany('INSERT INTO membership VALUES(?,?)',[(1,'z'),(2,'z'),(3,'a'),(4,'a'),(5,'i')])
        # Protein order differs from canonical cluster-name order.
        db.executemany('INSERT INTO edges VALUES(?,?,?,?,?)',[(1,2,99,.99,.99),(1,3,50,.8,.7),(2,3,70,.9,.8),(2,4,20,.6,.6)])
    data=[dict(cluster='z',proteins=[row('a'),row('b')]),dict(cluster='a',proteins=[row('c'),row('d')]),dict(cluster='i',proteins=[row('isolate')])]
    prepared=[(None,None,d,None) for d in data]
    nodes=[dict(cluster=d['cluster'],n_proteins=len(d['proteins'])) for d in data]
    return root,prepared,nodes


def test_complete_saved_graph_identity_support_mapping_and_isolates(tmp_path):
    root,prepared,nodes=graph(tmp_path)
    before=report.digest(root/'work/proteins.sqlite')
    edges,meta=report.similarity_edges(root,prepared,nodes,35)
    assert len(edges)==1
    e=edges[0];assert (e['source'],e['target'])==('a','z')
    assert e['mean_identity']==60 and e['min_identity']==50 and e['max_identity']==70
    assert e['protein_pairs']==2 and e['proteins_source']==1 and e['proteins_target']==2
    assert e['fraction_source']==.5 and e['fraction_target']==1
    assert e['min_pair_coverage']==.7 and meta['within_cluster_pairs']==1
    assert before==report.digest(root/'work/proteins.sqlite')
    edges,_=report.similarity_edges(root,prepared,nodes,60)
    assert edges[0]['protein_pairs']==1 and edges[0]['mean_identity']==70
    prepared[0][2]['proteins'][0]['protein_id']='wrong'
    with pytest.raises(ValueError,match='mapping differs'):report.similarity_edges(root,prepared,nodes,35)


def test_graph_rejects_subset_of_cluster_and_changed_manifest(tmp_path):
    root,prepared,nodes=graph(tmp_path)
    prepared[0][2]['proteins'].pop()
    with pytest.raises(ValueError,match='mapping differs'):report.similarity_edges(root,prepared,nodes,35)
    (root/'manifest.json').write_text(json.dumps(dict(output_sha256={'membership.tsv':'changed'})))
    with pytest.raises(ValueError,match='membership.tsv changed'):report.similarity_edges(root,prepared,nodes,35)


def payload(path):
    text=path.read_text();return json.loads(text.split('<script id="report-data" type="application/json">',1)[1].split('</script>',1)[0])


def test_report_only_uses_saved_model_fields_no_api_and_no_manifest_mutation(tmp_path,monkeypatch):
    folder,out=setup(tmp_path)
    monkeypatch.setenv('OPENAI_API_KEY','fake')
    calls=[]
    monkeypatch.setattr(llm,'call_api',lambda *a:(calls.append(1) or response(dict(predicted_gene='abcD',predicted_product='Model product',notes='Factual note'))))
    assert llm.main(argv(folder,out))==0 and len(calls)==2
    assert out.with_suffix('.html').exists()
    old_manifest=(out.parent/(out.stem+'_work/manifest.json')).read_bytes()
    old_csv=out.read_bytes()
    monkeypatch.delenv('OPENAI_API_KEY')
    monkeypatch.setattr(llm,'call_api',lambda *a:pytest.fail('Report-only called API'))
    assert llm.main(argv(folder,out)+['--report-only'])==0
    assert old_manifest==(out.parent/(out.stem+'_work/manifest.json')).read_bytes()
    assert out.read_bytes()==old_csv
    d=payload(out.with_suffix('.html'))
    assert len(d['nodes'])==2 and d['edges']==[] and not d['similarity']['available']
    assert all(n['predicted_product']=='Model product' and n['notes']=='Factual note' for n in d['nodes'])
    m=json.loads(out.with_name(out.stem+'_report_manifest.json').read_text());assert m['api_requests']==0
    # Report changes do not invalidate inference body/cache.
    monkeypatch.setenv('OPENAI_API_KEY','fake')
    assert llm.main(argv(folder,out)+['--resume'])==0
    assert json.loads((out.parent/(out.stem+'_work/manifest.json')).read_text())['api_requests']==0


def test_safe_embedded_untrusted_annotations_and_missing_prediction_file(tmp_path):
    folder,out=setup(tmp_path)
    assert llm.main(argv(folder,out)+['--report-only'])==2
    hostile='</script><img src=x onerror=alert(1)>'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,llm.FIELDS);w.writeheader()
        w.writerows(dict(cluster=p.stem,predicted_gene='unknown',predicted_product=hostile,notes=hostile) for p in sorted(folder.glob('*.csv')))
    assert llm.main(argv(folder,out)+['--report-only'])==0
    html=out.with_suffix('.html').read_text()
    assert hostile not in html
    assert payload(out.with_suffix('.html'))['nodes'][0]['notes']==hostile


def test_offline_browser_hover_filter_table_and_download(tmp_path):
    executable=os.environ.get('EET_BROWSER_EXECUTABLE')
    if not executable:
        if os.environ.get('REQUIRE_BROWSER_TESTS'):pytest.fail('Browser executable required')
        pytest.skip('Set EET_BROWSER_EXECUTABLE for actual browser verification')
    from playwright.sync_api import sync_playwright
    folder=tmp_path/'csv';folder.mkdir();output=tmp_path/'predictions.csv'
    groups={'c1':[row('a','multiheme cytochrome',hemes=4,domains='SLH [PF00395]')],
            'c2':[row('b','DnaJ chaperone',hemes=2,domains='DnaJ [PF00226]')],
            'c3':[row('c','hypothetical protein',hemes=2)]}
    for cluster,rows in groups.items():
        with (folder/(cluster+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    with output.open('w',newline='') as f:
        w=csv.DictWriter(f,llm.FIELDS);w.writeheader();w.writerows(dict(cluster=c,predicted_gene='unknown',predicted_product='Test product',notes='Useful note') for c in groups)
    clustering=tmp_path/'clustering';(clustering/'work').mkdir(parents=True)
    with sqlite3.connect(clustering/'work/proteins.sqlite') as db:
        db.executescript('CREATE TABLE proteins(n INTEGER PRIMARY KEY,original TEXT); CREATE TABLE membership(n INTEGER PRIMARY KEY,cluster TEXT); CREATE TABLE edges(a INTEGER,b INTEGER,identity_percent REAL,coverage_a REAL,coverage_b REAL);')
        db.executemany('INSERT INTO proteins VALUES(?,?)',[(1,'a'),(2,'b'),(3,'c')])
        db.executemany('INSERT INTO membership VALUES(?,?)',[(1,'c1'),(2,'c2'),(3,'c3')])
        db.execute('INSERT INTO edges VALUES(1,2,50,.8,.7)')
    assert llm.main(argv(folder,output)+['--report-only','--clustering',str(clustering)])==0
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=executable,headless=True,args=['--no-sandbox'])
        page=browser.new_page(viewport={'width':1450,'height':1100},offline=True,accept_downloads=True)
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(output.with_suffix('.html').as_uri());page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()');page.locator('#status').select_option('all')
        assert page.locator('#rows tr').count()==3
        point=page.evaluate('clusterEvidence.point("c1")');box=page.locator('canvas').bounding_box()
        page.mouse.move(box['x']+point['x'],box['y']+point['y'])
        assert page.locator('#tooltip').is_visible()
        assert 'Surface-domain' in page.locator('#tooltip').inner_text()
        assert 'Useful note' in page.locator('#tooltip').inner_text()
        page.locator('#rows tr[data-cluster="c1"]').click()
        assert 'Heme + surface, same protein' in page.locator('#details').inner_text()
        assert '4; 4–4' in page.locator('#details').inner_text()
        page.locator('#status').select_option('heme_surface');assert page.locator('#rows tr').count()==1
        page.locator('#status').select_option('known_other');assert page.locator('#rows tr').count()==1
        assert 'c2' in page.locator('#rows').inner_text()
        with page.expect_download() as download:page.locator('#download').click()
        with open(download.value.path(),newline='') as f:rows=list(csv.DictReader(f))
        assert len(rows)==1 and rows[0]['cluster']=='c2' and rows[0]['notes']=='Useful note'
        page.locator('#reset').click();page.locator('#status').select_option('all');page.locator('#search').fill('SLH');assert page.locator('#rows tr').count()==1
        page.locator('#reset').click();page.locator('#status').select_option('all');page.locator('#display-options > summary').click();page.locator('#color').select_option('annotation')
        assert len(page.locator('#legend span').all_inner_texts())==1
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==1  # every saved pair is shown by default
        assert page.evaluate('clusterEvidence.getRendered().edges.length')==1
        page.locator('#support').fill('2');assert page.evaluate('clusterEvidence.getHighlighted().edges.length')==0
        assert page.evaluate('clusterEvidence.getRendered().edges.length')==1
        page.locator('#support').fill('1')
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==1
        page.locator('#identity').fill('60')
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==0
        page.locator('#identity').fill('35')
        assert page.locator('#download-edges').count()==0
        with output.with_name(output.stem+'_similarity.csv').open(newline='') as f:exported=list(csv.DictReader(f))
        assert len(exported)==1 and exported[0]['source']=='c1' and float(exported[0]['mean_identity'])==50
        assert not errors
        artifact=os.environ.get('NETWORK_TEST_ARTIFACTS')
        if artifact:
            Path(artifact).mkdir(exist_ok=True);page.screenshot(path=str(Path(artifact)/'cluster-evidence-report.png'),full_page=True)
        browser.close()
