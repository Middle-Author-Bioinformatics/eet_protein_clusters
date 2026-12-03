#!/usr/bin/env python3
"""Independent MMseqs2 representative network alongside an existing EET run."""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from html.parser import HTMLParser
import json
import logging
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from common import command, dump, sha256, signature
from find_pdb_structures import proteins
from cluster_evidence_report import metrics, csv_text, NODE_FIELDS
from family_triage import apply as apply_triage
from structure_evidence import attach as attach_structures
from predict_cluster_annotations import evidence

LOG=logging.getLogger('eet-clusters')
FORMAT='query,target,pident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits'
EDGE_FIELDS=['source','target','representative_source','representative_target','identity_percent',
             'coverage_source','coverage_target','source_start','source_end','target_start','target_end',
             'aligned_columns','evalue','bitscore','short_local_match','reported_directions']


class ReportData(HTMLParser):
    def __init__(self):super().__init__();self.collect=False;self.parts=[]
    def handle_starttag(self,tag,attrs):
        if tag=='script' and dict(attrs).get('id')=='report-data':self.collect=True
    def handle_endtag(self,tag):
        if tag=='script':self.collect=False
    def handle_data(self,data):
        if self.collect:self.parts.append(data)


def read_report(path):
    if not path.is_file():raise ValueError(f'Missing family report: {path}. Run protein_pipeline.py --refresh-reports first.')
    parser=ReportData();parser.feed(path.read_text());data=json.loads(''.join(parser.parts))
    if data.get('view')!='families':raise ValueError('Supply the family overview HTML, not the sequence or representative report')
    return data


def membership(path):
    result={}
    with path.open(newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        if not {'protein_id','cluster'}<=set(reader.fieldnames or []):raise ValueError('Membership needs protein_id and cluster columns')
        for r in reader:
            pid,cluster=r['protein_id'],r['cluster']
            if not pid or not cluster or pid in result:raise ValueError(f'Invalid/duplicate membership: {pid!r}')
            result[pid]=cluster
    if not result:raise ValueError('Empty membership')
    return result


def choose_representatives(records,members,provided=None):
    groups=defaultdict(list)
    for pid,cluster in members.items():groups[cluster].append(pid)
    if provided is not None:
        selected=proteins(provided);chosen={}
        for pid,r in selected.items():
            if pid not in records or r['sequence']!=records[pid]['sequence']:raise ValueError(f'Representative ID/sequence differs from input: {pid}')
            cluster=members[pid]
            if cluster in chosen:raise ValueError(f'Multiple supplied representatives for {cluster}')
            chosen[cluster]=pid
        if set(chosen)!=set(groups):raise ValueError('Supply exactly one representative per existing cluster')
        return chosen
    return {c:min(ids,key=lambda p:(-len(records[p]['sequence']),p)) for c,ids in groups.items()}


def table(path,rows,fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)


def cached_stage(out,name,key,args,manifest,build):
    stamp=out/(name+'.stage.json')
    if args.resume and stamp.is_file():
        old=json.loads(stamp.read_text())
        if old['key']==key:
            for p,h in old['outputs'].items():
                file=out/p
                if not file.is_file() or sha256(file)!=h:raise ValueError(f'Changed/missing cached stage output: {file}; use a new output folder to rebuild')
            manifest['reused_stages'].append(name)
            manifest['reused_commands'][name]=old.get('commands',[])
            return {k:out/v for k,v in old['paths'].items()}
    work=Path(tempfile.mkdtemp(prefix=name+'-',dir=out/'work'))
    first=len(manifest['commands']);paths=build(work)
    relative={k:str(p.relative_to(out)) for k,p in paths.items()}
    dump(stamp,dict(key=key,paths=relative,commands=manifest['commands'][first:],outputs={str(p.relative_to(out)):sha256(p) for p in paths.values()}))
    return paths


def recluster(records,args,manifest,exe,version):
    key=signature(dict(sequences={p:signature(r['sequence']) for p,r in records.items()},version=version,threads=args.threads))
    internal={f'p{i:09d}':p for i,p in enumerate(sorted(records),1)}
    def build(w):
        faa=w/'proteins.faa'
        with faa.open('w') as f:
            for token,pid in internal.items():f.write(f'>{token}\n{records[pid]["sequence"]}\n')
        for label,cmd in [
            ('createdb',[exe,'createdb',faa,w/'seq']),
            ('cluster',[exe,'cluster',w/'seq',w/'clu',w/'tmp','--threads',args.threads]),
            ('membership',[exe,'createtsv',w/'seq',w/'seq',w/'clu',w/'members.tsv']),
            ('representatives',[exe,'createsubdb',w/'clu',w/'seq',w/'reps']),
            ('fasta',[exe,'convert2fasta',w/'reps',w/'reps.faa'])]:
            command(cmd,w/(label+'.log'),manifest)
        return dict(membership=w/'members.tsv',representatives=w/'reps.faa')
    paths=cached_stage(args.output,'mmseqs-clustering',key,args,manifest,build)
    raw=[]
    for line in paths['membership'].read_text().splitlines():
        pair=line.split('\t')
        if len(pair)!=2 or any(p not in internal for p in pair):raise ValueError('Invalid MMseqs2 cluster membership')
        raw.append((internal[pair[0]],internal[pair[1]]))
    reps=sorted({a for a,b in raw});labels={r:f'mmseqs_{i:06d}' for i,r in enumerate(reps,1)}
    members={}
    for rep,pid in raw:
        if pid in members:raise ValueError('Duplicate MMseqs2 membership')
        members[pid]=labels[rep]
    if set(members)!=set(records):raise ValueError('MMseqs2 membership does not cover the input exactly')
    returned=proteins(paths['representatives'])
    if {internal[p] for p in returned}!=set(reps):raise ValueError('MMseqs2 representative extraction differs from membership')
    for token,r in returned.items():
        if r['sequence']!=records[internal[token]]['sequence']:raise ValueError('MMseqs2 representative sequence changed')
    return members,{labels[r]:r for r in reps}


def parse_hits(path,representatives,records,min_identity=0,min_coverage=0):
    best={};directions=defaultdict(set);counts=Counter()
    for number,line in enumerate(path.read_text().splitlines(),1):
        v=line.split('\t')
        if len(v)!=12:raise ValueError(f'{path}:{number}: expected {FORMAT}')
        q,t=v[:2]
        if q not in representatives or t not in representatives:raise ValueError('Unknown representative in MMseqs2 results')
        identity=float(v[2]);aln,qs,qe,ql,ts,te,tl=map(int,v[3:10]);ev,bits=map(float,v[10:])
        if (not all(math.isfinite(x) for x in [identity,ev,bits]) or not 0<=identity<=100 or ev<0 or bits<0 or aln<1
            or not 1<=qs<=qe<=ql or not 1<=ts<=te<=tl
            or ql!=len(records[representatives[q]['protein_id']]['sequence']) or tl!=len(records[representatives[t]['protein_id']]['sequence'])):
            raise ValueError(f'Invalid alignment numeric fields at row {number}')
        counts['raw_rows']+=1
        if q==t:counts['self_hits']+=1;continue
        qc,tc=(qe-qs+1)/ql,(te-ts+1)/tl
        if identity<min_identity or min(qc,tc)<min_coverage:counts['postfiltered_rows']+=1;continue
        a,b=sorted([q,t]);directions[a,b].add((q,t));source,target=representatives[a],representatives[b]
        if q!=a:qs,qe,ts,te,ql,tl,qc,tc=ts,te,qs,qe,tl,ql,tc,qc
        edge=dict(source=source['cluster'],target=target['cluster'],representative_source=source['protein_id'],representative_target=target['protein_id'],
                  identity_percent=identity,coverage_source=qc,coverage_target=tc,source_start=qs,source_end=qe,target_start=ts,target_end=te,
                  aligned_columns=aln,evalue=ev,bitscore=bits,short_local_match=min(qc,tc)<.5)
        rank=(-bits,ev,-identity,-min(qc,tc),qs,qe,ts,te)
        if (a,b) not in best or rank<best[a,b][0]:best[a,b]=(rank,edge)
    edges=[]
    for key,(_,e) in sorted(best.items()):
        e['reported_directions']=len(directions[key]);edges.append(e)
    counts['undirected_edges']=len(edges)
    return edges,dict(counts)


def connectivity(nodes,edges):
    adj={n['cluster']:set() for n in nodes}
    for e in edges:adj[e['source']].add(e['target']);adj[e['target']].add(e['source'])
    seen=set();sizes=[]
    for pid in adj:
        if pid in seen:continue
        todo=[pid];seen.add(pid)
        for x in todo:
            for y in adj[x]:
                if y not in seen:seen.add(y);todo.append(y)
        sizes.append(len(todo))
    return dict(families=len(nodes),edges=len(edges),components=len(sizes),isolated_families=sum(not x for x in adj.values()),largest_component=max(sizes,default=0))


def regroup_nodes(run,members,rules):
    rows={};paths=sorted((run/'cluster_csvs').glob('*.csv'))
    if not paths:raise ValueError('MMseqs2 re-clustering needs the existing cluster_csvs folder; export CSVs first')
    for path in paths:
        for row in evidence(path,None)['proteins']:
            if row['protein_id'] in rows:raise ValueError('Duplicate protein in cluster CSVs')
            rows[row['protein_id']]=row
    if set(rows)!=set(members):raise ValueError('Cluster CSV and input protein IDs must match exactly')
    groups=defaultdict(list)
    for pid,c in members.items():groups[c].append(rows[pid])
    prepared=[(None,None,dict(cluster=c,proteins=rr),None) for c,rr in sorted(groups.items())]
    nodes=[metrics(d,dict(predicted_gene='',predicted_product='',notes='New MMseqs2 family: no cluster-level model prediction has been inferred.'),rules) for _,_,d,_ in prepared]
    apply_triage(nodes,{})
    attach_structures(nodes,prepared,None)
    return nodes,dict(protein_csv_sha256={str(p):sha256(p) for p in paths})


def run(args):
    if args.threads<1 or not 0<=args.min_identity<=100 or not 0<=args.min_coverage<=1:raise ValueError('Use threads >=1, identity 0..100 and coverage 0..1')
    if args.evalue is not None and (not math.isfinite(args.evalue) or args.evalue<=0):raise ValueError('E-value must be finite and positive')
    if args.sensitivity is not None and (not math.isfinite(args.sensitivity) or args.sensitivity<=0):raise ValueError('Sensitivity must be finite and positive')
    if args.max_seqs is not None and args.max_seqs<1:raise ValueError('--max-seqs must be positive')
    args.input=args.input.resolve();args.run=args.run.resolve();args.output=args.output.resolve()
    if args.output==args.run or args.output in args.run.parents:raise ValueError('Use a separate output subfolder; never the original run root or its parent')
    report_path=(args.family_report or args.run/'cluster_report.html').resolve();source=read_report(report_path)
    records=proteins(args.input);original=membership(args.run/'clustering/membership.tsv')
    if set(records)!=set(original):raise ValueError('Input FASTA and existing membership IDs must match exactly')
    oldcounts=Counter(original.values())
    if {n['cluster']:n['n_proteins'] for n in source['nodes']}!=dict(oldcounts):raise ValueError('Family report and membership differ; refresh the complete family overview first')
    if args.cluster_method=='mmseqs' and args.representatives:raise ValueError('--representatives applies only to existing memberships')
    exe=shutil.which(args.mmseqs)
    if not exe:raise ValueError('MMseqs2 not found. Install: conda install -c conda-forge -c bioconda mmseqs2')
    v=subprocess.run([exe,'version'],capture_output=True,text=True)
    if v.returncode:raise ValueError('Cannot run mmseqs version')
    version=(v.stdout+v.stderr).strip()
    marker=args.output/'representative_network.json'
    if args.output.exists() and any(args.output.iterdir()):
        if not args.resume:raise ValueError('Output exists; use --resume or a new output folder')
        if not marker.is_file() or json.loads(marker.read_text()).get('tool')!='representative_network':
            raise ValueError('Refusing to write into an existing folder not created by representative_network.py')
    args.output.mkdir(parents=True,exist_ok=True);dump(marker,dict(tool='representative_network',schema=1));(args.output/'work').mkdir(exist_ok=True)
    manifest=dict(tool='representative_network',schema=1,started_utc=datetime.now(timezone.utc).isoformat(),commands=[],reused_stages=[],reused_commands={},
                  parameters={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},software={'mmseqs':version,'executable':exe},
                  sources={str(args.input):sha256(args.input),str(report_path):sha256(report_path),str(args.run/'clustering/membership.tsv'):sha256(args.run/'clustering/membership.tsv')},
                  script_sha256={p.name:sha256(p) for p in [Path(__file__),Path(__file__).with_name('cluster_evidence_viewer.js'),Path(__file__).with_name('cluster_evidence_viewer.html')]},
                  limitations=['Reconstruction of documented workflow, not a verified reproduction of the historical Cytoscape session.',
                    'Default MMseqs2 search is heuristic and result-limited, not an exhaustive pairwise matrix.',
                    'A representative local match is not evidence that every member of two families shares the same function.',
                    'Short/low-coverage matches can reflect shared domains; no link is forced to connect components.'])
    if args.cluster_method=='mmseqs':
        members,chosen=recluster(records,args,manifest,exe,version)
        nodes,meta=regroup_nodes(args.run,members,source['rules']);manifest.update(meta)
    else:
        members=original;chosen=choose_representatives(records,members,args.representatives);nodes=source['nodes']
        if args.representatives:manifest['sources'][str(args.representatives.resolve())]=sha256(args.representatives)
    mapping={f'r{i:06d}':dict(cluster=c,protein_id=pid,length_aa=len(records[pid]['sequence'])) for i,(c,pid) in enumerate(sorted(chosen.items()),1)}
    reps=args.output/'representatives.faa'
    with reps.open('w') as f:
        for token,r in mapping.items():f.write(f'>{token}\n{records[r["protein_id"]]["sequence"]}\n')
    table(args.output/'representatives.tsv',[dict(search_id=k,**v) for k,v in mapping.items()],['search_id','cluster','protein_id','length_aa'])
    table(args.output/'membership.tsv',[dict(protein_id=p,cluster=c) for p,c in sorted(members.items())],['protein_id','cluster'])
    table(args.output/'membership_crosswalk.tsv',[dict(protein_id=p,original_cluster=original[p],comparison_cluster=c,representative=chosen[c]) for p,c in sorted(members.items())],['protein_id','original_cluster','comparison_cluster','representative'])
    key=signature(dict(reps=sha256(reps),format=FORMAT,version=version,identity_mode=args.identity_mode,evalue=args.evalue,sensitivity=args.sensitivity,max_seqs=args.max_seqs,threads=args.threads))
    def search(w):
        command([exe,'createdb',reps,w/'seq'],w/'createdb.log',manifest)
        cmd=[exe,'search',w/'seq',w/'seq',w/'hits',w/'tmp','--threads',args.threads]
        if args.identity_mode=='exact':cmd+=['--alignment-mode','3']
        if args.evalue is not None:cmd+=['-e',args.evalue]
        if args.sensitivity is not None:cmd+=['-s',args.sensitivity]
        if args.max_seqs is not None:cmd+=['--max-seqs',args.max_seqs]
        command(cmd,w/'search.log',manifest)
        command([exe,'convertalis',w/'seq',w/'seq',w/'hits',w/'hits.tsv','--format-output',FORMAT],w/'convertalis.log',manifest)
        return dict(hits=w/'hits.tsv')
    paths=cached_stage(args.output,'representative-search',key,args,manifest,search)
    raw=args.output/'raw_mmseqs_hits.tsv';shutil.copyfile(paths['hits'],raw)
    edges,counts=parse_hits(raw,mapping,records,args.min_identity,args.min_coverage)
    table(args.output/'cytoscape_edges.tsv',edges,EDGE_FIELDS)
    reps_bycluster={r['cluster']:r for r in mapping.values()}
    for n in nodes:n['representative_protein']=reps_bycluster[n['cluster']]['protein_id'];n['representative_length']=reps_bycluster[n['cluster']]['length_aa']
    fields=NODE_FIELDS+['representative_protein','representative_length']
    table(args.output/'cytoscape_nodes.tsv',nodes,fields)
    identity_label='MMseqs2 exact aligned identity' if args.identity_mode=='exact' else 'MMseqs2 reported identity (default score-based estimate)'
    report_edges=[dict(e,protein_pairs=1,mean_identity=e['identity_percent'],min_identity=e['identity_percent'],max_identity=e['identity_percent'],min_pair_coverage=min(e['coverage_source'],e['coverage_target'])) for e in edges]
    stats=[dict(network='representative_search',scope='new independent search',**connectivity(nodes,edges))]
    if source['similarity'].get('available'):
        stats.append(dict(network='original_family_network',scope=source['similarity'].get('source_scope','saved_graph'),**connectivity(source['nodes'],source['edges'])))
    table(args.output/'connectivity.tsv',stats,['network','scope','families','edges','components','isolated_families','largest_component'])
    payload=dict(source,view='representatives',nodes=nodes,edges=report_edges,default_view='all',family_report=os.path.relpath(report_path,args.output),
                 triage_counts=dict(Counter(n['screening_decision'] for n in nodes)),cluster_method=args.cluster_method,
                 similarity=dict(available=True,source_kind='representative_search',min_identity=args.min_identity,default_support=1,total_edges=len(edges),truncated=False,
                                 metric=identity_label,source_notice='Independent MMseqs2 search between one representative per family; not the original MCL input graph.'),
                 node_csv=csv_text(nodes,fields),edge_csv=csv_text(edges,EDGE_FIELDS),limitations=source['limitations']+manifest['limitations'])
    if args.cluster_method=='mmseqs':payload['annotation_method']='not_inferred'
    script=Path(__file__).with_name('cluster_evidence_viewer.js');template=Path(__file__).with_name('cluster_evidence_viewer.html')
    encoded=json.dumps(payload,allow_nan=False,ensure_ascii=False).replace('&','\\u0026').replace('<','\\u003c').replace('>','\\u003e').replace('\u2028','\\u2028').replace('\u2029','\\u2029')
    (args.output/'index.html').write_text(template.read_text().replace('@@DATA@@',encoded).replace('@@SCRIPT@@',script.read_text()))
    for name in ['search','cluster']:
        help_result=subprocess.run([exe,name,'-h'],capture_output=True,text=True)
        (args.output/(name+'_help.txt')).write_text(help_result.stdout+help_result.stderr)
    manifest.update(completed_utc=datetime.now(timezone.utc).isoformat(),counts=counts,connectivity=stats,identity_metric=identity_label,
                    output_sha256={p.name:sha256(p) for p in args.output.iterdir() if p.is_file() and p.name!='manifest.json'},
                    skipped=['NR search','domain search','LLM inference','existing MCL modification'])
    dump(args.output/'manifest.json',manifest)
    LOG.info('Wrote %s: %d families, %d edges, %d components',args.output/'index.html',len(nodes),len(edges),stats[0]['components'])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--input',type=Path,required=True,help='Original protein FAA, matching the existing run')
    p.add_argument('--run',type=Path,required=True,help='Existing pipeline output root with membership and family report')
    p.add_argument('--output',type=Path,required=True,help='Separate comparison output folder')
    p.add_argument('--family-report',type=Path,help='Override the existing cluster_report.html path')
    p.add_argument('--cluster-method',choices=['existing','mmseqs'],default='existing',help='Keep MCL families, or create separate MMseqs2 families without modifying them')
    p.add_argument('--representatives',type=Path,help='Optional original-ID FAA containing exactly one verified representative per existing cluster')
    p.add_argument('--mmseqs',default='mmseqs',help='MMseqs2 executable')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--identity-mode',choices=['default','exact'],default='default',help='Use historical-style search defaults or explicitly compute exact alignment identity')
    p.add_argument('--evalue',type=float,help='Override installed MMseqs2 search default')
    p.add_argument('--sensitivity',type=float,help='Override installed MMseqs2 search default')
    p.add_argument('--max-seqs',type=int,help='Override installed MMseqs2 prefilter result limit')
    p.add_argument('--min-identity',type=float,default=0,help='Post-search percent-identity filter; no additional cutoff by default')
    p.add_argument('--min-coverage',type=float,default=0,help='Post-search coordinate-span coverage required on both representatives')
    p.add_argument('--resume',action='store_true',help='Reuse checksum-validated completed stages')
    args=p.parse_args(argv);logging.basicConfig(level=logging.INFO,format='%(levelname)s %(message)s')
    try:run(args)
    except (ValueError,OSError,KeyError,json.JSONDecodeError) as exc:LOG.error('%s',exc);return 2
    return 0


if __name__=='__main__':sys.exit(main())
