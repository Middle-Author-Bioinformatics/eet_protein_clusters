import csv
import json
from pathlib import Path
from argparse import Namespace

import pytest
import find_pdb_structures as pdb
from test_family_triage import sample
from test_cluster_evidence_report import payload
import predict_cluster_annotations as llm

SEQ='TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN'


def args(**changes):
    values=dict(min_identity=.9,min_query_coverage=.7,evalue=1e-5,max_hits=20)
    return Namespace(**dict(values,**changes))


def search(identity=1,qb=1,qe=46,subject_length=46):
    return dict(total_count=1,result_set=[dict(identifier='1CRN_1',services=[dict(service_type='sequence',nodes=[dict(match_context=[dict(sequence_identity=identity,query_length=46,subject_length=subject_length,query_beg=qb,query_end=qe,subject_beg=1,subject_end=qe-qb+1,evalue=1e-20,bitscore=100)])])])])


def entity(sequence=SEQ):
    return dict(entity_poly=dict(pdbx_seq_one_letter_code_can=sequence),rcsb_polymer_entity_container_identifiers=dict(auth_asym_ids=['A'],reference_sequence_identifiers=[dict(database_accession='P01542',database_name='UniProt')]))


def entry(kind='experimental'):
    return dict(rcsb_entry_info=dict(structure_determination_methodology=kind,resolution_combined=[1.5]),exptl=[dict(method='X-RAY DIFFRACTION')],struct=dict(title='Crambin'))


class Fake:
    def __init__(self,result=None,target=SEQ,kind='experimental'):self.result=result or search();self.target=target;self.kind=kind
    def json(self,url,body=None):
        if url==pdb.SEARCH:
            assert body['request_options']['results_content_type']==['experimental'];return self.result
        return entity(self.target) if 'polymer_entity' in url else entry(self.kind)


def test_accessions_assembly_suffix_versions_and_ambiguous_ids():
    assert pdb.accession('GCA_014836905.1_ASM1483690v1MBD8037286.1 annotation')=='MBD8037286.1'
    assert pdb.accession('GCA_123456789.1_ASM123v12AAK34500.2')=='AAK34500.2'
    assert pdb.accession('WP_123456789.1')=='WP_123456789.1'
    assert pdb.accession('sp|P01542|CRAM')=='P01542'
    assert pdb.accession('protein_without_accession')==''


def test_exact_partial_homolog_and_coverage_are_distinct():
    hits,_=pdb.find(SEQ,Fake(),args())
    assert hits[0]['match_type']=='identical_full_sequence' and hits[0]['query_coverage']==1
    hits,_=pdb.find(SEQ,Fake(search(qe=40),target=SEQ[:40]),args())
    assert hits[0]['match_type']=='identical_aligned_region' and hits[0]['query_coverage']==40/46
    hits,_=pdb.find(SEQ,Fake(search(identity=.92),target='A'+SEQ[1:]),args())
    assert hits[0]['match_type']=='homolog_template'
    assert pdb.find(SEQ,Fake(search(qe=20),target=SEQ[:20]),args())[0]==[]
    assert pdb.find(SEQ,Fake(kind='computational'),args())[0]==[]
    with pytest.raises(ValueError):pdb.find(SEQ,Fake(search(qe=47)),args())


def test_lookup_deduplicates_sequence_queries_and_preserves_accession_claim(tmp_path,monkeypatch):
    fasta=tmp_path/'p.faa';fasta.write_text('>sp|P01542|CRAM\n'+SEQ+'\n>GCA_014836905.1_ASM1483690v1MBD8037286.1\n'+SEQ+'\n>short\nMACDE\n')
    calls=[]
    monkeypatch.setattr(pdb.Client,'json',lambda self,url,body=None:(calls.append(url) or Fake().json(url,body)))
    out=tmp_path/'out'
    assert pdb.main(['--input',str(fasta),'--output',str(out)])==0
    with (out/'structures.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==3 and rows[0]['accession_confirmed']=='True' and rows[1]['accession_confirmed']=='False'
    assert rows[1]['protein_accession']=='MBD8037286.1' and rows[2]['status']=='not_assessed_short_sequence'
    assert calls.count(pdb.SEARCH)==1


def test_lookup_errors_do_not_become_no_structure(tmp_path,monkeypatch):
    fasta=tmp_path/'p.faa';fasta.write_text('>p\n'+SEQ+'\n')
    def fail(*a):raise ValueError('Network unavailable')
    monkeypatch.setattr(pdb.Client,'json',fail)
    out=tmp_path/'out'
    assert pdb.main(['--input',str(fasta),'--output',str(out)])==2
    with (out/'structures.csv').open() as f:assert next(csv.DictReader(f))['status']=='lookup_error'


def test_structure_import_remains_separate_from_function_prediction(tmp_path,monkeypatch):
    folder,out=sample(tmp_path);structures=tmp_path/'structures.csv'
    with structures.open('w',newline='') as f:
        w=csv.DictWriter(f,pdb.FIELDS);w.writeheader();w.writerow(dict(protein_id='p2',status='matched',pdb_id='1CRN',entity_id='1',chains='A',match_type='homolog_template',sequence_identity=.95,query_coverage=.9))
    assert llm.main(['--input',str(folder),'--output',str(out),'--report-only','--structures',str(structures)])==0
    d=payload(out.with_suffix('.html'));unknown=next(n for n in d['nodes'] if n['cluster']=='b')
    assert unknown['structure_template_proteins']==1 and unknown['structure_identical_proteins']==0
    assert unknown['screening_decision']=='unknown' and unknown['predicted_product']=='Model product'


def test_representatives_only_are_assessed_no_hit_propagation(tmp_path,monkeypatch):
    fasta=tmp_path/'p.faa';fasta.write_text('>a\n'+SEQ+'\n>b\n'+SEQ+'AA\n>c\n'+SEQ+'\n')
    membership=tmp_path/'members.tsv';membership.write_text('protein_id\tcluster\na\tf1\nb\tf1\nc\tf2\n')
    focus=tmp_path/'triage.csv';focus.write_text('cluster,focus\nf1,True\nf2,False\n')
    calls=[]
    monkeypatch.setattr(pdb,'find',lambda seq,*a:(calls.append(seq) or ([],0)))
    out=tmp_path/'out'
    assert pdb.main(['--input',str(fasta),'--output',str(out),'--membership',str(membership),'--focus-families',str(focus),'--representatives'])==0
    with (out/'structures.csv').open() as f:rows={r['protein_id']:r for r in csv.DictReader(f)}
    assert calls==[SEQ+'AA'] and rows['a']['status']==rows['c']['status']=='not_assessed'
    assert rows['b']['status']=='no_qualifying_match'


def test_coordinate_download_resume_and_hash_validation(tmp_path,monkeypatch):
    fasta=tmp_path/'p.faa';fasta.write_text('>sp|P01542|CRAM\n'+SEQ+'\n')
    monkeypatch.setattr(pdb.Client,'json',lambda self,url,body=None:Fake().json(url,body))
    monkeypatch.setattr(pdb.time,'sleep',lambda *a:None)
    calls=[]
    class Response:
        def __enter__(self):return self
        def __exit__(self,*a):pass
        def read(self):return b'data_1CRN\n#\n'
    monkeypatch.setattr(pdb,'urlopen',lambda *a,**k:(calls.append(1) or Response()))
    out=tmp_path/'out';base=['--input',str(fasta),'--output',str(out),'--download']
    assert pdb.main(base)==0 and len(calls)==1
    assert pdb.main(base+['--resume'])==0 and len(calls)==1
    (out/'mmcif/1CRN.cif').write_text('changed by user')
    assert pdb.main(base+['--resume'])==2 and len(calls)==1


def test_json_cache_preserves_valid_no_hits_and_requeries_corruption(tmp_path,monkeypatch):
    ns=Namespace(force=False,retries=0,requests_per_second=10,timeout=10)
    monkeypatch.setattr(pdb.time,'sleep',lambda *a:None)
    calls=[]
    class Response:
        def __enter__(self):return self
        def __exit__(self,*a):pass
        def read(self):return b''
    monkeypatch.setattr(pdb,'urlopen',lambda *a,**k:(calls.append(1) or Response()))
    client=pdb.Client(tmp_path,ns)
    assert client.json(pdb.SEARCH,{'query':'test'})=={} and len(calls)==1
    client=pdb.Client(tmp_path,ns)
    assert client.json(pdb.SEARCH,{'query':'test'})=={} and len(calls)==1
    next(p for p in tmp_path.glob('*.json') if not p.name.endswith('.stamp.json')).write_text('corrupt')
    client=pdb.Client(tmp_path,ns)
    assert client.json(pdb.SEARCH,{'query':'test'})=={} and len(calls)==2
