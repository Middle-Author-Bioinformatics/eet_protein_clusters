"""Recreate missing work without touching memberships or downstream analyses."""
from argparse import Namespace
import csv
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess

import pytest

import cluster_proteins as cp
from common import normalize,sha256,dump,mark_stage
from rebuild_clustering_work import search_key
import protein_pipeline as pp
from test_csv_export import saved
import export_cluster_csvs as ex
from test_cluster_evidence_report import payload


def fixture(tmp_path):
    root,member,nr,domains,*_=saved(tmp_path)
    source=tmp_path/'proteins.faa'
    source.write_text(''.join(p.read_text() for p in sorted((root/'clustering/clusters').glob('*.faa'))))
    clustering=root/'clustering';work=clustering/'work';work.mkdir()
    db,_=normalize([('',source)],work/'proteins.faa',work/'proteins.sqlite',clustering/'id_mapping.tsv')
    settings=dict(evalue=1e-5,min_identity=35,min_coverage=.5,sensitivity='very-sensitive',
        weight='neglog10-evalue',evalue_cap=200,block_size=.4,threads=2,hits=None)
    args=Namespace(**settings)
    lengths=dict(db.execute('SELECT n,length FROM proteins'))
    internal=f'p0000000001\tp0000000002\t60\t6\t1\t6\t1\t6\t1e-20\t100\t{lengths[1]}\t{lengths[2]}\n'
    (work/'diamond_hits.tsv').write_text(internal)
    cp.build_graph(db,work/'diamond_hits.tsv',work/'edges.abc',args,internal=True)
    cp.write_clusters(db,work/'proteins.faa',[[1,2],[3]],clustering);db.close()
    mark_stage(work/'diamond.stage.json',search_key(work/'proteins.faa','test diamond',args),[work/'diamond_hits.tsv'])
    manifest=dict(parameters=settings,input_sha256=sha256(source),software={'diamond':'test diamond'},
        output_sha256={p:sha256(clustering/p) for p in ['membership.tsv','id_mapping.tsv','cluster_summary.tsv']})
    dump(clustering/'manifest.json',manifest)
    ex.export_csvs(member,nr,domains,root/'cluster_csvs')
    family=root/'families/cluster_000001';family.mkdir(parents=True)
    for name in ['alignment.full.faa','alignment.curated.faa','profile.hmm','tree.nwk']:
        (family/name).write_text('Existing expensive result: '+name)
    (root/'index.html').write_text('<h1>Existing index</h1>')
    dump(root/'manifest.json',dict(workflow='protein_families',parameters={'domain_db':'pfam'},input_sha256=sha256(source)))
    return root,source,internal


def protected(root):
    paths=[*root.joinpath('families').rglob('*'),*root.joinpath('nr_annotated').rglob('*'),
           *root.joinpath('domains').rglob('*'),*root.joinpath('clustering/clusters').glob('*.faa'),
           root/'manifest.json',root/'index.html',root/'clustering/manifest.json',
           root/'clustering/membership.tsv',root/'clustering/id_mapping.tsv']
    return {p:sha256(p) for p in paths if p.is_file()}


def command(root,source,mode='--rebuild-clustering-work'):
    return ['--input',str(source),'--output',str(root),'--threads','3',mode,'--resume']


def forbid_downstream(monkeypatch):
    def forbidden(*a,**k):raise AssertionError('Recovery invoked a downstream task or full preflight')
    for name in ['preflight','child','reports','command']:
        monkeypatch.setattr(pp,name,forbidden)


def test_rebuild_missing_work_runs_only_self_search_and_preserves_partition(tmp_path,monkeypatch):
    root,source,hits=fixture(tmp_path);before=protected(root)
    shutil.rmtree(root/'clustering/work')
    forbid_downstream(monkeypatch)
    calls=[]
    monkeypatch.setattr(cp,'tool_version',lambda *a:'test diamond')
    def search(args,normalized,work,output,manifest):
        calls.append('protein-versus-protein')
        assert args.threads==3 and args.min_identity==35
        assert args.output!=root/'clustering'
        output.write_text(hits)
    monkeypatch.setattr(cp,'diamond_search',search)
    assert pp.main(command(root,source))==0
    assert calls==['protein-versus-protein'] and protected(root)==before
    with sqlite3.connect(root/'clustering/work/proteins.sqlite') as db:
        assert dict(db.execute('SELECT p.original,m.cluster FROM proteins p JOIN membership m ON p.n=m.n'))==dict(p2='cluster_000001',p1='cluster_000001',negative='cluster_000002')
        assert db.execute('SELECT COUNT(*) FROM edges').fetchone()[0]==1
    d=payload(root/'cluster_report_sequences.html')
    assert len(d['nodes'])==3 and d['similarity']['complete_similarity_available']
    assert d['similarity']['original_partition_preserved']
    assert d['annotation_method']=='not_inferred'
    manifest=json.loads((root/'report_refresh_manifest.json').read_text())
    assert manifest['api_requests']==0 and manifest['work_rebuild']['search_source']=='diamond_all_versus_all'
    assert set(manifest['skipped_analyses'])=={'MCL','NR','domains','alignments','HMMs','trees'}
    # A second recovery must reuse its new cache even if original threads/version differ.
    monkeypatch.setattr(cp,'tool_version',lambda *a:pytest.fail('Recovered raw cache should be reusable'))
    monkeypatch.setattr(cp,'diamond_search',lambda *a:pytest.fail('Repeated recovery need not search again'))
    assert pp.main(command(root,source))==0
    assert json.loads((root/'clustering/work_rebuild_manifest.json').read_text())['search_reused']


def test_missing_database_reuses_valid_raw_hits_without_any_external_tool(tmp_path,monkeypatch):
    root,source,_=fixture(tmp_path);before=protected(root)
    (root/'clustering/work/proteins.sqlite').unlink()
    forbid_downstream(monkeypatch)
    monkeypatch.setattr(cp,'diamond_search',lambda *a:pytest.fail('Existing valid raw hits should be reused'))
    monkeypatch.setattr(cp,'tool_version',lambda *a:pytest.fail('No executable is needed to reuse valid hits'))
    assert pp.main(command(root,source))==0
    assert protected(root)==before
    manifest=json.loads((root/'clustering/work_rebuild_manifest.json').read_text())
    assert manifest['search_reused'] and Path(manifest['previous_work_backup']).is_dir()


def test_failed_rebuild_keeps_previous_work_and_all_results(tmp_path,monkeypatch):
    root,source,_=fixture(tmp_path);before=protected(root)
    (root/'clustering/work/diamond.stage.json').unlink()
    old_db=sha256(root/'clustering/work/proteins.sqlite')
    monkeypatch.setattr(cp,'tool_version',lambda *a:'test diamond')
    def fail(*a):raise ValueError('Simulated all-versus-all failure')
    monkeypatch.setattr(cp,'diamond_search',fail)
    assert pp.main(command(root,source))==2
    assert protected(root)==before and sha256(root/'clustering/work/proteins.sqlite')==old_db


def test_changed_input_or_membership_rejected_before_search(tmp_path,monkeypatch):
    root,source,_=fixture(tmp_path)
    monkeypatch.setattr(cp,'diamond_search',lambda *a:pytest.fail('Invalid recovery should not search'))
    original=source.read_bytes();source.write_text(source.read_text()+'\n')
    assert pp.main(command(root,source))==2
    source.write_bytes(original)
    member=root/'clustering/membership.tsv';member.write_text(member.read_text().replace('cluster_000002','cluster_000001'))
    assert pp.main(command(root,source))==2


def test_custom_hits_missing_not_silently_replaced(tmp_path,monkeypatch):
    root,source,_=fixture(tmp_path)
    path=root/'clustering/manifest.json';m=json.loads(path.read_text());m['parameters']['hits']=str(tmp_path/'missing.tsv');path.write_text(json.dumps(m))
    monkeypatch.setattr(cp,'diamond_search',lambda *a:pytest.fail('Custom hits cannot be replaced by DIAMOND'))
    assert pp.main(command(root,source))==2


def test_report_refresh_uses_existing_predictions_without_api_or_work_rebuild(tmp_path,monkeypatch):
    root,source,_=fixture(tmp_path);before=protected(root)
    pred=root/'cluster_predictions.csv'
    with pred.open('w',newline='') as f:
        w=csv.DictWriter(f,['cluster','predicted_gene','predicted_product','notes']);w.writeheader()
        w.writerows(dict(cluster=c,predicted_gene='modelGene',predicted_product='Model product',notes='Model note') for c in ['cluster_000001','cluster_000002'])
    import predict_cluster_annotations as llm
    monkeypatch.setattr(llm,'call_api',lambda *a:pytest.fail('Pipeline must not call API'))
    monkeypatch.setattr(cp,'diamond_search',lambda *a:pytest.fail('Reports only must not search'))
    forbid_downstream(monkeypatch)
    assert pp.main(command(root,source,'--refresh-reports'))==0
    d=payload(root/'cluster_report.html')
    assert all(n['predicted_gene']=='modelGene' and n['notes']=='Model note' for n in d['nodes'])
    assert d['annotation_method']=='saved_cluster_predictions' and protected(root)==before


def test_real_diamond_rebuild_after_deleting_work_skips_mcl_and_nr(tmp_path,monkeypatch):
    if not shutil.which('diamond'):pytest.skip('Real DIAMOND executable not installed')
    root,source,_=fixture(tmp_path);before=protected(root)
    shutil.rmtree(root/'clustering/work')
    forbid_downstream(monkeypatch)
    assert pp.main(command(root,source))==0
    assert protected(root)==before
    m=json.loads((root/'clustering/work_rebuild_manifest.json').read_text())
    assert [Path(c[0]).name for c in m['commands']]==['diamond','diamond']
    assert m['counts']['proteins']==3
