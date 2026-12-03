from itertools import combinations
import random

import networkx as nx
import pytest

from sparse_network import BalancedEdges
import cluster_evidence_report as report
from test_cluster_evidence_report import graph


def edge(a,b,identity):return dict(source=a,target=b,identity_percent=identity)


def select(nodes,edges,k=5,cap=0):
    selector=BalancedEdges(nodes,k)
    for e in sorted(edges,key=lambda e:(-e['identity_percent'],str(e['source']),str(e['target']))):selector.add(e)
    return selector.finish(cap)


def components(nodes,edges,cutoff=0):
    g=nx.Graph();g.add_nodes_from(nodes)
    g.add_edges_from((e['source'],e['target']) for e in edges if e['identity_percent']>=cutoff)
    return {frozenset(c) for c in nx.connected_components(g)}


def test_low_identity_bridge_survives_dense_groups_and_no_edges_are_invented():
    nodes=list(range(21));full=[]
    for start in [0,10]:full += [edge(a,b,90) for a,b in combinations(range(start,start+10),2)]
    bridge=edge(8,18,36);full.append(bridge)
    chosen,meta=select(nodes,full,2)
    assert bridge in chosen and len(chosen)<len(full)
    assert all(e in full for e in chosen)
    assert components(nodes,chosen)==components(nodes,full)
    assert meta['components']==2  # Includes the isolated protein.
    assert len(chosen)<=(2+1)*len(nodes)
    assert select(nodes,full,2)==(chosen,meta)


def test_components_are_preserved_at_every_higher_identity_cutoff():
    rng=random.Random(184);nodes=list(range(120));full=[]
    for a,b in combinations(nodes,2):
        if rng.random()<.25:full.append(edge(a,b,rng.choice([35,36,50,70,90,99])))
    chosen,_=select(nodes,full,3)
    for cutoff in [35,36,40,50,60,70,80,90,99,100]:
        assert components(nodes,chosen,cutoff)==components(nodes,full,cutoff)
    # Each protein retains its strongest k available matches, including tie order.
    ordered=sorted(full,key=lambda e:(-e['identity_percent'],str(e['source']),str(e['target'])))
    for n in nodes:
        strongest=[e for e in ordered if n in (e['source'],e['target'])][:3]
        assert all(e in chosen for e in strongest)


def test_cap_cannot_remove_backbone_and_rejects_too_small_cap():
    full=[edge(a,b,100-a-b) for a,b in combinations(range(10),2)]
    chosen,meta=select(range(10),full,5,9)
    assert len(chosen)==9 and meta['truncated']
    assert components(range(10),chosen)==components(range(10),full)
    with pytest.raises(ValueError,match='too small to preserve connectivity'):select(range(10),full,5,8)


def test_dense_network_has_bounded_display_edges_and_keeps_all_proteins():
    n=350;full=[edge(a,b,80) for a,b in combinations(range(n),2)]
    chosen,meta=select(range(n),full,5)
    assert meta['eligible_edges']==n*(n-1)//2 and meta['backbone_edges']==n-1
    assert len(chosen)<6*n and len(chosen)<len(full)//10
    assert {p for e in chosen for p in (e['source'],e['target'])}==set(range(n))
    assert meta['sparsified'] and not meta['truncated']


def test_full_similarity_csv_retains_low_identity_and_omitted_display_edges(tmp_path):
    root,prepared,_=graph(tmp_path);csv_path=tmp_path/'complete.csv'
    chosen,meta=report.sequence_edges(root,prepared,0,0,mode='balanced',neighbors=1,display_identity=35,full_csv=csv_path)
    assert len(chosen)==2 and meta['total_edges']==4 and meta['eligible_edges']==3
    assert min(e['identity_percent'] for e in chosen)>=35
    assert len(csv_path.read_text().splitlines())==5
    assert ',20.0,' in csv_path.read_text()
    all_edges,all_meta=report.sequence_edges(root,prepared,0,0,mode='all',display_identity=0)
    assert len(all_edges)==4 and not all_meta['sparsified']


def test_empty_and_invalid_input():
    assert select(['isolated'],[])[1]['components']==1
    with pytest.raises(ValueError):BalancedEdges([],0)
    s=BalancedEdges(['a','b','c']);s.add(edge('a','b',40))
    with pytest.raises(ValueError,match='descending'):s.add(edge('b','c',50))


def test_browser_balanced_overview_reduces_lines_but_keeps_context(tmp_path):
    import csv
    import os
    import sqlite3
    from pathlib import Path
    if not os.environ.get('EET_BROWSER_EXECUTABLE'):
        if os.environ.get('REQUIRE_BROWSER_TESTS'):pytest.fail('Browser required')
        pytest.skip('Set EET_BROWSER_EXECUTABLE')
    from playwright.sync_api import sync_playwright
    from test_cluster_votes import row
    import predict_cluster_annotations as llm
    from test_cluster_evidence_report import payload
    root=tmp_path/'clustering';(root/'work').mkdir(parents=True)
    n=120;names=[f'p{i:03d}' for i in range(n)]+['isolated']
    full=[]
    for start in [0,60]:full += [edge(names[a],names[b],90) for a,b in combinations(range(start,start+60),2)]
    full.append(edge('p059','p060',36))
    full.append(edge('p000','isolated',20))
    numbers={name:i+1 for i,name in enumerate(names)}
    with sqlite3.connect(root/'work/proteins.sqlite') as db:
        db.executescript('CREATE TABLE proteins(n INTEGER PRIMARY KEY,original TEXT); CREATE TABLE membership(n INTEGER PRIMARY KEY,cluster TEXT); CREATE TABLE edges(a INTEGER,b INTEGER,identity_percent REAL,coverage_a REAL,coverage_b REAL);')
        db.executemany('INSERT INTO proteins VALUES(?,?)',[(numbers[p],p) for p in names])
        db.executemany('INSERT INTO membership VALUES(?,?)',[(numbers[p],'z' if p!='isolated' else 'i') for p in names])
        db.executemany('INSERT INTO edges VALUES(?,?,?,?,?)',[(numbers[e['source']],numbers[e['target']],e['identity_percent'],.8,.8) for e in full])
    rows=[row(p,hemes=3,domains='SLH [PF00395]' if p=='p000' else '') for p in names[:-1]]
    prepared=[(tmp_path/'z.csv','fixture',dict(cluster='z',proteins=rows),None),
              (tmp_path/'i.csv','fixture',dict(cluster='i',proteins=[row('isolated',hemes=0)]),None)]
    out=tmp_path/'predictions.csv'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,llm.FIELDS);w.writeheader();w.writerows(dict(cluster=c,predicted_gene='',predicted_product='Test family',notes='') for c in ['z','i'])
    report.write_report(out,prepared,root)
    d=payload(out.with_name(out.stem+'_sequences.html'))
    assert len(d['edges'])<6*len(names) and len(d['edges'])<len(full)//3
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=os.environ['EET_BROWSER_EXECUTABLE'],headless=True,args=['--no-sandbox'])
        page=browser.new_page(offline=True,viewport={'width':1450,'height':1100});errors=[]
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto(out.with_name(out.stem+'_sequences.html').as_uri())
        page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()')
        assert page.locator('#identity').input_value()=='35'
        rendered=page.evaluate('clusterEvidence.getRendered()')
        assert len(rendered['nodes'])==121
        assert components(names,rendered['edges'])==components(names,full,35)
        camera=page.evaluate('clusterEvidence.getCamera()');coords=page.evaluate('clusterEvidence.coordinates()')
        page.locator('#status').select_option('heme_surface')
        assert page.evaluate('clusterEvidence.getHighlighted().nodes.map(n=>n.protein_id)')==['p000']
        assert len(page.evaluate('clusterEvidence.getRendered().edges'))==len(d['edges'])
        assert page.evaluate('clusterEvidence.getCamera()')==camera
        page.locator('#display-options > summary').click();page.locator('#identity').fill('85')
        high=page.evaluate('clusterEvidence.getRendered()')
        assert components(names,high['edges'])==components(names,full,85)
        page.locator('#identity').fill('95')
        assert page.evaluate('clusterEvidence.getRendered().edges.length')==0
        assert page.evaluate('clusterEvidence.getRendered().nodes.length')==121
        page.locator('#identity').fill('35');page.wait_for_function('clusterEvidence.isSettled()')
        assert page.evaluate('clusterEvidence.coordinates()')==coords
        # Context remains interactive when only one protein is highlighted.
        point=page.evaluate('clusterEvidence.point("p119")');box=page.locator('canvas').bounding_box()
        page.mouse.click(box['x']+point['x'],box['y']+point['y'])
        assert page.locator('#details h2').inner_text()=='p119'
        assert page.evaluate('clusterEvidence.getHighlighted().nodes.length')==1
        if os.environ.get('NETWORK_TEST_ARTIFACTS'):
            folder=Path(os.environ['NETWORK_TEST_ARTIFACTS']);folder.mkdir(exist_ok=True)
            page.screenshot(path=str(folder/'balanced-sequence-network.png'),full_page=True)
        assert not errors;browser.close()
