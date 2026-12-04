import csv
import json
import os
from pathlib import Path
import random
import shutil
from types import SimpleNamespace

import pytest

import representative_network as rep
import cluster_evidence_report as report
from test_family_triage import sample
from test_cluster_evidence_report import payload


def fixture(tmp_path):
    folder,summary=sample(tmp_path)
    source=report.write_report(summary,[(p,report.digest(p),__import__('predict_cluster_annotations').evidence(p,None),None) for p in sorted(folder.glob('*.csv'))])
    cluster=tmp_path/'clustering';cluster.mkdir()
    rep.table(cluster/'membership.tsv',[dict(protein_id=f'p{i}',cluster=c) for i,c in enumerate(['a','b','c'],1)],['protein_id','cluster'])
    faa=tmp_path/'input.faa'
    rng=random.Random(75);aa='ACDEFGHIKLMNPQRSTVWY';common=''.join(rng.choices(aa,k=100))
    seqs=[common+''.join(rng.choices(aa,k=300)),common+''.join(rng.choices(aa,k=300)),''.join(rng.choices(aa,k=400))]
    faa.write_text(''.join(f'>p{i}\n{s}\n' for i,s in enumerate(seqs,1)))
    return faa,source


def fake_mmseqs(monkeypatch):
    calls=[]
    monkeypatch.setattr(rep.shutil,'which',lambda exe:'/fake/mmseqs')
    monkeypatch.setattr(rep.subprocess,'run',lambda *a,**kw:SimpleNamespace(returncode=0,stdout='test-version/defaults',stderr=''))
    def command(cmd,log,manifest):
        cmd=list(map(str,cmd));calls.append(cmd);manifest['commands'].append(cmd);Path(log).write_text('fake control')
        if cmd[1]=='createtsv':Path(cmd[5]).write_text('p000000001\tp000000001\np000000001\tp000000002\np000000003\tp000000003\n')
        if cmd[1]=='convert2fasta':
            parent=Path(cmd[2]).parent;records=rep.proteins(parent/'proteins.faa')
            Path(cmd[3]).write_text(''.join(f'>{p}\n{records[p]["sequence"]}\n' for p in ['p000000001','p000000003']))
        if cmd[1]=='convertalis':
            parent=Path(cmd[2]).parent.parent.parent
            n=len(rep.proteins(parent/'representatives.faa'))
            Path(cmd[5]).write_text('r000001\tr000002\t28\t80\t1\t80\t400\t1\t80\t400\t1e-8\t50\n' if n>1 else '')
    monkeypatch.setattr(rep,'command',command)
    return calls


def args(faa,source,out,extra=()):
    return ['--input',str(faa),'--run',str(faa.parent),'--family-report',str(source),'--output',str(out),*extra]


def test_representative_choice_and_supplied_sequence_validation(tmp_path):
    records={p:dict(sequence=s) for p,s in [('z','AAAA'),('a','AAAA'),('b','AAA'),('c','AAAAAA')]}
    members=dict(z='x',a='x',b='x',c='y')
    assert rep.choose_representatives(records,members)=={'x':'a','y':'c'}
    supplied=tmp_path/'r.faa';supplied.write_text('>z\nAAAA\n>c\nAAAAAA\n')
    assert rep.choose_representatives(records,members,supplied)=={'x':'z','y':'c'}
    supplied.write_text('>z\nAAAT\n>c\nAAAAAA\n')
    with pytest.raises(ValueError,match='differs'):rep.choose_representatives(records,members,supplied)


def test_direction_deduplication_coordinates_and_short_matches(tmp_path):
    p=tmp_path/'hits';p.write_text('r1\tr2\t28\t20\t1\t20\t100\t30\t49\t200\t1e-6\t30\n'
        'r2\tr1\t31\t25\t50\t74\t200\t3\t27\t100\t1e-8\t40\n'
        'r1\tr1\t100\t100\t1\t100\t100\t1\t100\t100\t0\t200\n')
    mapping=dict(r1=dict(cluster='a',protein_id='p1'),r2=dict(cluster='b',protein_id='p2'))
    records=dict(p1=dict(sequence='A'*100),p2=dict(sequence='A'*200))
    e,counts=rep.parse_hits(p,mapping,records)
    assert len(e)==1 and e[0]['reported_directions']==2 and counts['self_hits']==1
    assert e[0]['source_start']==3 and e[0]['target_start']==50 and e[0]['coverage_source']==.25
    assert e[0]['short_local_match'] and e[0]['identity_percent']==31
    assert rep.parse_hits(p,mapping,records,35,.5)[0]==[]
    p.write_text(p.read_text().replace('1e-8','nan'))
    with pytest.raises(ValueError,match='Invalid alignment'):rep.parse_hits(p,mapping,records)


def test_preserves_original_annotations_defaults_and_resume(tmp_path,monkeypatch):
    faa,source=fixture(tmp_path);before=report.digest(source);calls=fake_mmseqs(monkeypatch);out=tmp_path/'comparison'
    assert rep.main(args(faa,source,out))==0
    d=payload(out/'index.html');assert d['view']=='representatives' and d['default_view']=='all'
    assert len(d['nodes'])==3 and len(d['edges'])==1
    assert all(n['predicted_gene']=='modelGene' for n in d['nodes'])
    assert d['edges'][0]['identity_percent']==28 and d['edges'][0]['min_pair_coverage']==.2
    search=next(c for c in calls if c[1]=='search')
    assert not any(flag in search for flag in ['-e','-c','--min-seq-id','--alignment-mode','--max-seqs'])
    assert report.digest(source)==before
    assert rep.main(args(faa,source,out,['--resume']))==0 and len(calls)==3
    m=json.loads((out/'manifest.json').read_text())
    assert m['reused_stages']==['representative-search'] and m['reused_commands']['representative-search']
    # Changing display/post-search filters does not rerun MMseqs2.
    assert rep.main(args(faa,source,out,['--resume','--min-coverage','.5']))==0 and len(calls)==3
    assert payload(out/'index.html')['edges']==[]
    stage=json.loads((out/'representative-search.stage.json').read_text());(out/stage['paths']['hits']).write_text('changed')
    assert rep.main(args(faa,source,out,['--resume']))==2


def test_separate_mmseqs_memberships_do_not_inherit_model_predictions(tmp_path,monkeypatch):
    faa,source=fixture(tmp_path);fake_mmseqs(monkeypatch);out=tmp_path/'mmseqs'
    # Move the existing CSVs into the normal pipeline location.
    (tmp_path/'csv').rename(tmp_path/'cluster_csvs')
    before=report.digest(tmp_path/'clustering/membership.tsv')
    assert rep.main(args(faa,source,out,['--cluster-method','mmseqs','--identity-mode','exact']))==0
    d=payload(out/'index.html');assert len(d['nodes'])==2
    assert all(n['cluster'].startswith('mmseqs_') and n['predicted_gene']=='' for n in d['nodes'])
    assert sorted(n['n_proteins'] for n in d['nodes'])==[1,2]
    assert d['annotation_method']=='not_inferred'
    assert report.digest(tmp_path/'clustering/membership.tsv')==before
    m=json.loads((out/'manifest.json').read_text());assert '--alignment-mode' in next(c for c in m['commands'] if c[1]=='search')
    assert rep.main(args(faa,source,out,['--cluster-method','mmseqs','--identity-mode','exact','--resume']))==0
    assert set(json.loads((out/'manifest.json').read_text())['reused_stages'])=={'mmseqs-clustering','representative-search'}


def test_cannot_overwrite_existing_pipeline_folder(tmp_path,monkeypatch):
    faa,source=fixture(tmp_path);fake_mmseqs(monkeypatch)
    assert rep.main(args(faa,source,tmp_path,['--resume']))==2
    assert rep.main(args(faa,source,tmp_path/'clustering',['--resume']))==2


def test_real_mmseqs_local_domain_link_and_recluster(tmp_path):
    if not shutil.which('mmseqs'):
        if os.environ.get('REQUIRE_MMSEQS_TESTS'):pytest.fail('Install mmseqs2 for required control')
        pytest.skip('Install mmseqs2 for real integration control')
    faa,source=fixture(tmp_path);out=tmp_path/'real'
    assert rep.main(args(faa,source,out,['--threads','2','--identity-mode','exact']))==0
    with (out/'cytoscape_edges.tsv').open() as f:edges=list(csv.DictReader(f,delimiter='\t'))
    assert any(e['source']=='a' and e['target']=='b' and float(e['coverage_source'])<.5 for e in edges)
    (tmp_path/'csv').rename(tmp_path/'cluster_csvs')
    assert rep.main(args(faa,source,tmp_path/'recluster',['--cluster-method','mmseqs','--threads','2']))==0
    assert len(rep.membership(tmp_path/'recluster/membership.tsv'))==3


def test_browser_representative_network_keeps_one_pair_edges_and_context(tmp_path,monkeypatch):
    exe=os.environ.get('EET_BROWSER_EXECUTABLE')
    if not exe:
        if os.environ.get('REQUIRE_BROWSER_TESTS'):pytest.fail('Browser required')
        pytest.skip('Set EET_BROWSER_EXECUTABLE')
    faa,source=fixture(tmp_path);fake_mmseqs(monkeypatch);out=tmp_path/'view'
    assert rep.main(args(faa,source,out))==0
    monkeypatch.undo()  # Restore subprocess before launching the actual browser.
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path=exe,headless=True,args=['--no-sandbox'])
        page=browser.new_page(offline=True,viewport={'width':1450,'height':1100});errors=[]
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.goto((out/'index.html').as_uri());page.wait_for_function('window.clusterEvidence && clusterEvidence.isSettled()')
        assert page.locator('#status').input_value()=='all'
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==1
        assert page.locator('#support-control').is_hidden()
        page.locator('#network-details-summary').click()
        assert 'score-based estimate' in page.locator('#network-notice').inner_text()
        page.locator('#network-details-summary').click()
        page.locator('#rows tr[data-cluster="a"]').click();assert 'Representative: p1' in page.locator('#details').inner_text()
        page.locator('#display-options > summary').click();page.locator('#identity').fill('35')
        assert page.evaluate('clusterEvidence.getVisible().edges.length')==0
        page.locator('#reset').click();assert page.evaluate('clusterEvidence.getVisible().edges.length')==1
        if os.environ.get('NETWORK_TEST_ARTIFACTS'):
            folder=Path(os.environ['NETWORK_TEST_ARTIFACTS']);folder.mkdir(exist_ok=True)
            page.screenshot(path=str(folder/'representative-network.png'),full_page=True)
        assert not errors;browser.close()
