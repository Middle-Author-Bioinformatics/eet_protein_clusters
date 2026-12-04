"""Every sequence retained, exact saved edges, and actionable report paths."""
import csv
import json
import os
from pathlib import Path

import pytest

import cluster_evidence_report as report
import predict_cluster_annotations as llm
from test_cluster_evidence_report import graph, payload


def saved(tmp_path, monkeypatch, cap=50000):
    root,prepared,_=graph(tmp_path)
    folder=tmp_path/'cluster_csvs';folder.mkdir()
    output=tmp_path/'cluster_predictions.csv'
    for _,_,data,_ in prepared:
        for row in data['proteins']:
            row['top_nr_product']='NR product '+row['protein_id']
            row['domains']=''
            row['heme_motif_count']=0
        if data['cluster']=='z':
            data['proteins'][0].update(heme_motif_count=3,domains='SLH [PF00395]|SLH [PF00395]')
            data['proteins'][1].update(domains='LysM [cd00118]')
        if data['cluster']=='i':
            data['proteins'][0].pop('heme_motif_count')
        with (folder/(data['cluster']+'.csv')).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,list(data['proteins'][0]));writer.writeheader();writer.writerows(data['proteins'])
    with output.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,llm.FIELDS);writer.writeheader()
        writer.writerows(dict(cluster=data['cluster'],predicted_gene='modelGene',predicted_product='Model product',notes='Useful cluster note') for _,_,data,_ in prepared)
    monkeypatch.delenv('OPENAI_API_KEY',raising=False)
    monkeypatch.setattr(llm,'call_api',lambda *a:pytest.fail('Report refresh must not call API'))
    before=output.read_bytes();db_hash=report.digest(root/'work/proteins.sqlite')
    assert llm.main(['--input',str(folder),'--output',str(output),'--clustering',str(tmp_path),'--report-only','--report-min-identity','35','--sequence-max-edges',str(cap)])==0
    assert output.read_bytes()==before and report.digest(root/'work/proteins.sqlite')==db_hash
    return folder,output,root


def test_all_sequence_nodes_annotations_row_evidence_and_capped_exact_edges(tmp_path,monkeypatch):
    _,out,_=saved(tmp_path,monkeypatch,2)
    d=payload(out.with_name(out.stem+'_sequences.html'))
    assert d['view']=='sequences' and len(d['nodes'])==5
    nodes={n['protein_id']:n for n in d['nodes']}
    assert nodes['a']['cluster']==nodes['b']['cluster']=='z'
    assert nodes['a']['domains']==['SLH [PF00395]'] and nodes['a']['heme_motif_count']==3
    assert nodes['b']['heme_motif_count']==0 and nodes['b']['surface_domain']=='Yes'
    assert nodes['isolate']['heme_motif_count'] is None
    assert nodes['b']['top_nr_product']=='NR product b'
    assert [(e['source'],e['target'],e['identity_percent']) for e in d['edges']]==[('a','b',99),('b','c',70)]
    assert d['edges'][1]['coverage_a']==.9 and d['edges'][1]['coverage_b']==.8
    assert d['similarity']['total_edges']==3 and d['similarity']['truncated']
    assert 'isolate' not in {e['source'] for e in d['edges']}  # dot retained without an edge
    with out.with_name(out.stem+'_sequence_evidence.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==5 and all(r['predicted_gene']=='modelGene' for r in rows)
    assert next(r for r in rows if r['protein_id']=='isolate')['heme_motif_count']==''
    manifest=json.loads(out.with_name(out.stem+'_report_manifest.json').read_text())
    assert manifest['sequences']==5 and manifest['api_requests']==0
    assert len(manifest['output_sha256'])==9
    assert payload(out.with_suffix('.html'))['sequence_report']==out.stem+'_sequences.html'


def test_uncapped_sequences_include_within_and_between_cluster_pairs(tmp_path,monkeypatch):
    _,out,_=saved(tmp_path,monkeypatch,0)
    d=payload(out.with_name(out.stem+'_sequences.html'))
    assert len(d['edges'])==3 and not d['similarity']['truncated']
    assert {(e['source'],e['target']) for e in d['edges']}=={('a','b'),('a','c'),('b','c')}


def test_graph_paths_pipeline_clustering_work_file_and_wrong_explicit_path(tmp_path):
    root,_,_=graph(tmp_path)
    for path in [tmp_path,root,root/'work',root/'work/proteins.sqlite']:
        assert report.resolve_clustering(path,tmp_path)==root
    assert report.resolve_clustering(None,tmp_path)==root
    missing=tmp_path/'wrong'
    with pytest.raises(ValueError) as exc:report.resolve_clustering(missing,tmp_path)
    assert str(missing.resolve()) in str(exc.value) and 'EET_RUN' in str(exc.value)
    assert 'work/proteins.sqlite' in str(exc.value)


def test_missing_summary_lists_real_prediction_filename(tmp_path,monkeypatch,caplog):
    folder,out,_=saved(tmp_path,monkeypatch)
    assert llm.main(['--input',str(folder),'--output',str(out.with_name('cluster_predictions_llm.csv')),'--report-only'])==2
    assert str(out.with_name('cluster_predictions_llm.csv')) in caplog.text
    assert 'cluster_predictions.csv' in caplog.text and 'actual filename' in caplog.text


def test_no_saved_graph_still_has_every_sequence_and_no_invented_links(tmp_path,monkeypatch):
    folder,out,root=saved(tmp_path,monkeypatch)
    (root/'work/proteins.sqlite').rename(root/'work/moved.sqlite')
    assert llm.main(['--input',str(folder),'--output',str(out),'--report-only'])==0
    d=payload(out.with_name(out.stem+'_sequences.html'))
    assert len(d['nodes'])==5 and d['edges']==[] and not d['similarity']['available']
    assert 'inventory' in d['similarity']['reason']


def test_sequence_browser_color_cluster_filter_hover_and_downloads(tmp_path,monkeypatch):
    executable=os.environ.get('EET_BROWSER_EXECUTABLE')
    if not executable:
        if os.environ.get('REQUIRE_BROWSER_TESTS'):pytest.fail('CI must provide browser')
        pytest.skip('Set EET_BROWSER_EXECUTABLE for browser test')
    from playwright.sync_api import sync_playwright
    _,out,_=saved(tmp_path,monkeypatch)
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=executable,headless=True,args=['--no-sandbox'])
        page=browser.new_page(offline=True,accept_downloads=True,viewport={'width':1450,'height':1100})
        errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(out.with_name(out.stem+'_sequences.html').as_uri());page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()');page.locator('#status').select_option('all')
        assert page.locator('#color').input_value()=='cluster'
        assert page.locator('header').bounding_box()['height']<70
        assert 'singletons' not in page.locator('#report-description').inner_text()
        assert page.locator('#network-notice').is_hidden() and page.locator('#count').is_hidden()
        assert page.locator('#triage-summary').is_hidden()
        assert page.locator('#legend-title').inner_text()=='Cluster colors'
        canvas_box=page.locator('canvas').bounding_box();legend_box=page.locator('#legend-panel').bounding_box()
        assert legend_box['x']>=canvas_box['x']+canvas_box['width']
        details_height=page.locator('#details').bounding_box()['height']
        coordinates=page.evaluate('clusterEvidence.coordinates()')
        page.locator('#legend-title').click();assert page.locator('#legend').is_hidden()
        assert page.locator('#details').bounding_box()['height']>details_height
        assert page.evaluate('clusterEvidence.coordinates()')==coordinates
        page.locator('#legend-title').click();assert page.locator('#legend').is_visible()
        assert page.locator('#support-control').is_hidden()
        assert page.evaluate('clusterEvidence.getVisible().nodes.length')==5
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==3
        assert page.evaluate('new Set(clusterEvidence.data.nodes.filter(n=>n.cluster==="z").map(n=>n.cluster_color)).size')==1
        page.locator('#status').select_option('heme_surface')
        assert page.evaluate('clusterEvidence.getVisible().nodes.map(n=>n.protein_id)')==['a']
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        assert page.evaluate('clusterEvidence.getRendered().edges.length')==3
        page.locator('#reset').click()
        page.locator('#group-summary').click();page.locator('#surface-group').select_option('yes')
        assert set(page.evaluate('clusterEvidence.getHighlighted().nodes.map(n=>n.protein_id)'))=={'a','b'}
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        page.locator('#group-summary').click()
        page.locator('#reset').click();page.locator('#status').select_option('all')
        page.locator('#cluster-filter').select_option('z')
        assert page.locator('#rows tr').count()==2
        assert page.evaluate('clusterEvidence.getHighlighted().edges.length')==3
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        # Stop layout movement for deterministic physical hover and drag.
        page.locator('#display-options > summary').click()
        page.locator('#identity').fill('100')
        page.locator('#network-details-summary').click()
        assert 'Balanced display' in page.locator('#network-notice').inner_text()
        page.locator('#network-details-summary').click()
        assert page.evaluate('clusterEvidence.getRendered().edges.length')==0
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==5
        point=page.evaluate('clusterEvidence.point("a")');box=page.locator('canvas').bounding_box()
        page.mouse.move(box['x']+point['x'],box['y']+point['y'])
        assert page.locator('#tooltip').is_visible()
        assert 'NR product a' in page.locator('#tooltip').inner_text()
        assert 'z' in page.locator('#tooltip').inner_text()
        page.locator('#rows tr[data-node="a"]').click()
        assert '3' in page.locator('#details').inner_text()
        assert 'Cluster notes' in page.locator('#details').inner_text()
        assert 'Sequence connections' not in page.locator('#details').inner_text()
        assert 'direct matches plotted' not in page.locator('#details').inner_text()
        page.locator('#rows tr[data-node="b"]').click()
        facts=page.locator('#details').inner_text()
        assert 'LysM' in facts and 'SLH' not in facts  # own evidence, not inherited family domains
        assert page.evaluate('clusterEvidence.data.nodes.find(n=>n.protein_id==="b").heme_protein')=='No'
        page.locator('#cluster-filter').select_option('i');page.locator('#rows tr').click()
        assert 'Unavailable' in page.locator('#details').inner_text()
        with page.expect_download() as dl:page.locator('#download').click()
        with open(dl.value.path(),newline='') as f:rows=list(csv.DictReader(f))
        assert len(rows)==1 and rows[0]['protein_id']=='isolate' and rows[0]['heme_motif_count']==''
        page.locator('#reset').click();page.locator('#status').select_option('all');page.locator('#identity').fill('60')
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==2
        assert page.evaluate('clusterEvidence.getRendered().edges.length')==2
        assert page.locator('#download-edges').count()==0
        assert page.evaluate('clusterEvidence.getVisible().edges.map(e=>e.identity_percent)')==[99,70]
        page.locator('#reset').click();page.locator('#status').select_option('all');page.locator('#search').fill('NR product b')
        assert page.locator('#rows tr').count()==1
        assert page.locator('#rows tr').first.locator('td').first.inner_text()=='b'
        page.locator('#reset').click();page.locator('#status').select_option('all');page.locator('#rows tr[data-node="a"]').click()
        if os.environ.get('NETWORK_TEST_ARTIFACTS'):
            folder=Path(os.environ['NETWORK_TEST_ARTIFACTS']);folder.mkdir(exist_ok=True)
            page.screenshot(path=str(folder/'sequence-evidence-report.png'),full_page=True)
        assert not errors
        page.locator('#report-links a').click();page.wait_for_function('window.clusterEvidence.data.view==="families"')
        assert page.locator('#rows tr').count()==3
        preview(out.parent/'clustering')
        assert llm.main(['--input',str(out.parent/'cluster_csvs'),'--output',str(out),'--report-only'])==0
        page.goto(out.with_name(out.stem+'_sequences.html').as_uri());page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()');page.locator('#status').select_option('all')
        page.locator('#network-details-summary').click()
        assert 'Partial exported network' in page.locator('#count').inner_text()
        assert 'Partial similarity data' in page.locator('#network-notice').inner_text()
        assert 'Full SQLite similarity graph is missing' in page.locator('#layout-note').inner_text()
        assert page.evaluate('clusterEvidence.getVisible().nodes.length')==5
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==2
        large=tmp_path/'large';(large/'cluster_csvs').mkdir(parents=True)
        with (large/'cluster_csvs/z.csv').open('w',newline='') as f:
            fields=[*llm.INPUT_FIELDS,'heme_motif_count'];w=csv.DictWriter(f,fields);w.writeheader()
            w.writerows(dict(protein_id=f'large_{i:03d}',top_nr_product='NR product',top_nr_taxon='Bacterium',domains='',heme_motif_count=2) for i in range(205))
        with (large/'summary.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,llm.FIELDS);w.writeheader();w.writerow(dict(cluster='z',predicted_gene='unknown',predicted_product='Model product',notes=''))
        assert llm.main(['--input',str(large/'cluster_csvs'),'--output',str(large/'summary.csv'),'--report-only'])==0
        page.goto((large/'summary_sequences.html').as_uri());page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()');page.locator('#status').select_option('all')
        assert page.evaluate('clusterEvidence.getVisible().nodes.length')==205
        assert 'similarity unavailable' in page.locator('#network-details-summary').inner_text()
        page.locator('#network-details-summary').click()
        assert 'No sequence-match data loaded' in page.locator('#network-notice').inner_text()
        page.locator('#network-details-summary').click()
        assert page.locator('#rows tr').count()==200
        page.locator('#table-next').click();assert page.locator('#rows tr').count()==5
        page.locator('#table-prev').click();assert page.locator('#rows tr').count()==200
        with page.expect_download() as dl:page.locator('#download').click()
        with open(dl.value.path(),newline='') as f:assert len(list(csv.DictReader(f)))==205
        assert not errors
        browser.close()


def preview(root):
    """Export only three of five node records and two of the eligible edges."""
    import sqlite3
    with sqlite3.connect(root/'work/proteins.sqlite') as db:
        members=db.execute('SELECT p.original,m.cluster,p.n FROM proteins p JOIN membership m ON p.n=m.n ORDER BY p.n').fetchall()
    def write(name,fields,rows):
        with (root/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
    write('membership.tsv',['protein_id','cluster'],[dict(protein_id=p,cluster=c) for p,c,n in members])
    write('protein_network_nodes.tsv',['id','protein_id','cluster'],[dict(id='node-'+str(n),protein_id=p,cluster=c) for p,c,n in members if n<=3])
    write('protein_network_edges.tsv',['source','target','identity_percent','coverage_a','coverage_b'],[
        dict(source='node-1',target='node-2',identity_percent=99,coverage_a=.99,coverage_b=.99),
        dict(source='node-1',target='node-3',identity_percent=50,coverage_a=.8,coverage_b=.7)])
    (root/'work/proteins.sqlite').rename(root/'work/proteins.backup.sqlite')


def test_missing_work_graph_recovers_only_exported_links_and_keeps_all_dots(tmp_path,monkeypatch):
    from saved_similarity_graph import fingerprint
    folder,out,root=saved(tmp_path,monkeypatch)
    preview(root);before=fingerprint(root)
    assert report.resolve_clustering(root,tmp_path)==root
    assert llm.main(['--input',str(folder),'--output',str(out),'--clustering',str(root),'--report-only'])==0
    d=payload(out.with_name(out.stem+'_sequences.html'))
    assert len(d['nodes'])==5
    assert {(e['source'],e['target']) for e in d['edges']}=={('a','b'),('a','c')}
    assert d['similarity']['source_scope']=='exported_preview'
    assert not d['similarity']['complete_similarity_available']
    assert d['similarity']['preview_proteins']==3 and d['similarity']['membership_proteins']==5
    assert 'Unexported alignments are unavailable' in d['similarity']['source_notice']
    assert fingerprint(root)==before and not (root/'work/proteins.sqlite').exists()
    manifest=json.loads(out.with_name(out.stem+'_report_manifest.json').read_text())
    assert len(manifest['similarity']['source_sha256'])==3 and manifest['api_requests']==0
    # a-c was only 50%; the missing b-c 70% link must not be invented.
    family=payload(out.with_suffix('.html'))
    assert len(family['edges'])==1 and family['edges'][0]['mean_identity']==50


@pytest.mark.parametrize('change',['membership','endpoint','coverage'])
def test_bad_exported_preview_fails_instead_of_inventing_similarities(tmp_path,monkeypatch,change):
    folder,out,root=saved(tmp_path,monkeypatch);preview(root)
    if change=='membership':
        p=root/'protein_network_nodes.tsv';p.write_text(p.read_text().replace('node-1\ta\tz','node-1\ta\twrong'))
    elif change=='endpoint':
        p=root/'protein_network_edges.tsv';p.write_text(p.read_text().replace('node-1\tnode-2','unknown\tnode-2'))
    else:
        p=root/'protein_network_edges.tsv';p.write_text(p.read_text().replace('0.99\t0.99','1.9\t0.99'))
    assert llm.main(['--input',str(folder),'--output',str(out),'--report-only'])==2


def test_same_mcl_family_is_not_exported_as_an_all_to_all_clique(tmp_path):
    import sqlite3
    root,prepared,_=graph(tmp_path)
    with sqlite3.connect(root/'work/proteins.sqlite') as db:
        db.execute("UPDATE membership SET cluster='z' WHERE n=3")
        db.execute('DELETE FROM edges WHERE a=1 AND b=3')
    prepared[0][2]['proteins'].append(prepared[1][2]['proteins'].pop(0))
    edges,meta=report.sequence_edges(root,prepared,35,0)
    assert {(e['source'],e['target']) for e in edges}=={('a','b'),('b','c')}
    assert not meta['truncated']
    # A and C are in the same family through B; never invent an A-C alignment.
    assert {r['protein_id'] for r in prepared[0][2]['proteins']}=={'a','b','c'}


def test_default_balanced_report_keeps_full_csv_and_filters_display(tmp_path,monkeypatch):
    folder,out,root=saved(tmp_path,monkeypatch,2)
    assert llm.main(['--input',str(folder),'--output',str(out),'--clustering',str(root),'--report-only'])==0
    d=payload(out.with_name(out.stem+'_sequences.html'))
    assert d['default_view']=='all' and d['similarity']['min_identity']==35
    assert len(d['edges'])==3 and not d['similarity']['truncated']
    assert min(e['identity_percent'] for e in d['edges'])>=35
    assert d['similarity']['total_edges']==4 and d['similarity']['display_mode']=='balanced'
    with out.with_name(out.stem+'_sequence_similarity.csv').open() as f:
        assert len(list(csv.DictReader(f)))==4
    assert payload(out.with_suffix('.html'))['default_view']=='all'
