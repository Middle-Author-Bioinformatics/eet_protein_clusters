#!/usr/bin/env python3
"""Find experimental PDB sequence matches for FAA proteins; optional mmCIF download.

Python >=3.9 standard library only. An identical sequence match is distinct from
an accession-confirmed mapping, and homologs/partial matches are labeled.
"""
import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import logging
import math
from pathlib import Path
import re
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

SEARCH='https://search.rcsb.org/rcsbsearch/v2/query'
DATA='https://data.rcsb.org/rest/v1/core/'
LOG=logging.getLogger('pdb-lookup')
FIELDS=['protein_id','protein_accession','cluster','status','pdb_id','entity_id','chains',
        'match_type','accession_confirmed','sequence_identity','query_coverage','target_coverage',
        'query_start','query_end','target_start','target_end','evalue','bitscore',
        'experimental_methods','resolution_angstrom','title','pdb_url','coordinate_url',
        'query_results_total','query_results_truncated','notes']


def sha(value):return hashlib.sha256(value).hexdigest()


def accession(header):
    """GenBank/RefSeq protein accessions, including concatenated ASM...v1 headers."""
    token=header.split()[0]
    suffix=re.search(r'ASM\d+v\d+(.+)$',token)
    text=suffix[1] if suffix else token
    found=re.findall(r'(?<![A-Za-z0-9])(?:[A-Z]{2}_\d{5,12}|[A-Z]{3}\d{5,12})\.\d+(?!\d)',text)
    # UniProt IDs are accepted from explicit sp|...| or tr|...| headers only.
    uni=re.match(r'(?:sp|tr)\|([A-Z0-9]+)\|',token)
    return found[0] if len(set(found))==1 else (uni[1] if uni else '')


def proteins(path):
    paths=sorted(p for p in path.iterdir() if p.is_file() and re.search(r'\.(?:faa|fa|fasta)(?:\.gz)?$',p.name,re.I)) if path.is_dir() else [path]
    if not paths:raise ValueError('No protein FASTAs found')
    result={}
    for file in paths:
        opener=gzip.open if file.suffix=='.gz' else open
        with opener(file,'rt') as f:
            header=None;parts=[]
            for line in f:
                line=line.strip()
                if not line:continue
                if line.startswith('>'):
                    if header is not None:insert(result,header,''.join(parts))
                    header=line[1:];parts=[]
                elif header is None:raise ValueError(f'{file}: sequence before header')
                else:parts.append(line)
            if header is not None:insert(result,header,''.join(parts))
    if not result:raise ValueError('No protein records found')
    return result


def insert(result,header,sequence):
    if not header.strip():raise ValueError('Empty protein header')
    pid=header.split()[0];sequence=sequence.upper().rstrip('*')
    if pid in result or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWYBXZJUO]+',sequence):
        raise ValueError(f'Duplicate ID or invalid protein sequence: {pid}')
    result[pid]=dict(header=header,sequence=sequence,accession=accession(header))


class Client:
    def __init__(self,folder,args):
        self.folder=folder;self.args=args;self.last=0.;self.requests=0;self.reused=0;self.session={}
        folder.mkdir(parents=True,exist_ok=True)
    def json(self,url,body=None):
        request=json.dumps(dict(url=url,body=body),sort_keys=True).encode();key=sha(request)
        if key in self.session:
            self.reused+=1;return self.session[key]
        cache=self.folder/(key+'.json');stamp=self.folder/(key+'.stamp.json')
        if not self.args.force and cache.is_file() and stamp.is_file():
            try:
                raw=cache.read_bytes()
                if json.loads(stamp.read_text())['sha256']==sha(raw):
                    value=json.loads(raw);self.reused+=1;self.session[key]=value;return value
            except (ValueError,KeyError):pass
        for attempt in range(self.args.retries+1):
            delay=1/self.args.requests_per_second-(time.monotonic()-self.last)
            if delay>0:time.sleep(delay)
            self.last=time.monotonic();self.requests+=1
            try:
                req=Request(url,data=json.dumps(body).encode() if body is not None else None,
                    headers={'Content-Type':'application/json','User-Agent':'MAB-EET-StructureLookup/1.0'})
                with urlopen(req,timeout=self.args.timeout) as response:
                    raw=response.read();value=json.loads(raw) if raw else {}
                serialized=json.dumps(value,sort_keys=True).encode();cache.write_bytes(serialized)
                stamp.write_text(json.dumps(dict(sha256=sha(serialized),request=json.loads(request),retrieved_utc=datetime.now(timezone.utc).isoformat())))
                self.session[key]=value
                return value
            except HTTPError as exc:
                if exc.code not in {408,429,500,502,503,504} or attempt==self.args.retries:
                    raise ValueError(f'RCSB HTTP {exc.code} for {url}; no absence-of-structure claim accepted') from exc
            except (URLError,TimeoutError) as exc:
                if attempt==self.args.retries:raise ValueError(f'RCSB request failed: {exc}') from exc
            time.sleep(min(5,2**attempt))
        raise ValueError('RCSB request failed')


def query(sequence,args):
    return dict(query=dict(type='terminal',service='sequence',parameters=dict(
        evalue_cutoff=args.evalue,identity_cutoff=args.min_identity,sequence_type='protein',value=sequence)),
        return_type='polymer_entity',request_options=dict(paginate=dict(start=0,rows=args.max_hits),
        results_content_type=['experimental'],results_verbosity='verbose'))


def contexts(hit):
    return [m for s in hit.get('services',[]) if s.get('service_type')=='sequence'
            for n in s.get('nodes',[]) for m in n.get('match_context',[])]


def find(sequence,client,args):
    result=client.json(SEARCH,query(sequence,args));total=result.get('total_count',0)
    matches=[]
    for hit in result.get('result_set',[]):
        if not re.fullmatch(r'[A-Za-z0-9_]{4,20}_\d+',hit.get('identifier','')):
            raise ValueError('Unexpected PDB polymer-entity identifier')
        pdb,entity_id=hit['identifier'].rsplit('_',1)
        for context in contexts(hit):
            identity=float(context['sequence_identity']);qlen=int(context['query_length']);tlen=int(context['subject_length'])
            qb,qe,tb,te=(int(context[k]) for k in ['query_beg','query_end','subject_beg','subject_end'])
            if qlen!=len(sequence) or not (1<=qb<=qe<=qlen and 1<=tb<=te<=tlen) or not math.isfinite(identity) or not 0<=identity<=1:
                raise ValueError('RCSB alignment coordinates/identity disagree with query')
            qc=(qe-qb+1)/qlen;tc=(te-tb+1)/tlen
            if identity<args.min_identity or qc<args.min_query_coverage or float(context['evalue'])>args.evalue:continue
            entity=client.json(DATA+'polymer_entity/'+pdb+'/'+entity_id)
            entry=client.json(DATA+'entry/'+pdb)
            if entry.get('rcsb_entry_info',{}).get('structure_determination_methodology')!='experimental':continue
            target=entity.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can','')
            target=''.join(target.split()).upper()
            kind='identical_full_sequence' if target==sequence else ('identical_aligned_region' if identity==1 else 'homolog_template')
            refs=entity.get('rcsb_polymer_entity_container_identifiers',{}).get('reference_sequence_identifiers',[])
            matches.append(dict(pdb_id=pdb.upper(),entity_id=entity_id,
                chains='|'.join(entity.get('rcsb_polymer_entity_container_identifiers',{}).get('auth_asym_ids',[])),
                match_type=kind,sequence_identity=identity,query_coverage=qc,target_coverage=tc,
                query_start=qb,query_end=qe,target_start=tb,target_end=te,evalue=context['evalue'],bitscore=context['bitscore'],
                experimental_methods='|'.join(e.get('method','') for e in entry.get('exptl',[])),
                resolution_angstrom='|'.join(map(str,entry.get('rcsb_entry_info',{}).get('resolution_combined',[]))),
                title=entry.get('struct',{}).get('title',''),pdb_url='https://www.rcsb.org/structure/'+pdb.upper(),
                coordinate_url='https://files.rcsb.org/download/'+pdb.upper()+'.cif',
                query_results_total=total,query_results_truncated=total>args.max_hits,_references=refs,
                notes='Sequence match; does not by itself establish a structure from the query organism. Coverage describes the aligned polymer sequence, not modeled atomic coordinates.'))
        if not contexts(hit):raise ValueError('RCSB returned a hit without alignment metadata; cannot label it safely')
    return matches,total


def mapping(path):
    if path is None:return {}
    with path.open(newline='') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    if any(not r.get('protein_id') or not r.get('cluster') for r in rows) or len({r['protein_id'] for r in rows})!=len(rows):
        raise ValueError('Membership TSV needs unique protein_id and cluster values')
    return {r['protein_id']:r['cluster'] for r in rows}


def run(args):
    if not 0<args.min_identity<=1 or not 0<args.min_query_coverage<=1 or not 0<args.evalue<1 or args.max_hits<1 or args.max_proteins<0 or not 0<args.requests_per_second<=10 or not math.isfinite(args.timeout) or args.timeout<=0 or args.retries<0:
        raise ValueError('Invalid identity/coverage fractions, request rate or limits')
    records=proteins(args.input);members=mapping(args.membership)
    if args.membership and set(members)!=set(records):raise ValueError('Membership and FASTA IDs must match exactly')
    selected=set(records)
    if args.focus_families:
        if not members:raise ValueError('--focus-families needs --membership')
        with args.focus_families.open(newline='') as f:triage=list(csv.DictReader(f))
        if any('cluster' not in r or 'focus' not in r or r['focus'] not in {'True','False','true','false','1','0'} for r in triage):
            raise ValueError('--focus-families needs generated triage CSV with cluster,focus columns')
        keep={r['cluster'] for r in triage if r['focus'].lower() in {'true','1'}}
        if not keep<=set(members.values()):raise ValueError('Focus CSV contains unknown clusters')
        selected={pid for pid in selected if members[pid] in keep}
    if args.representatives:
        if not members:raise ValueError('--representatives needs --membership')
        groups=defaultdict(list)
        for pid in selected:groups[members[pid]].append(pid)
        selected={min(ids,key=lambda p:(-len(records[p]['sequence']),p)) for ids in groups.values()}
    if args.max_proteins:selected=set(sorted(selected)[:args.max_proteins])
    manifest_path=args.output/'manifest.json'
    if args.output.exists() and any(args.output.iterdir()):
        if not (args.resume or args.force) or not manifest_path.is_file() or json.loads(manifest_path.read_text()).get('tool')!='find_pdb_structures':
            raise ValueError('Choose a new output directory or use --resume for this tool\'s own output')
    previous=json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
    args.output.mkdir(parents=True,exist_ok=True)
    client=Client(args.output/'cache',args);seen={};failures={};errors=0
    manifest=dict(tool='find_pdb_structures',schema=1,status='running',started_utc=datetime.now(timezone.utc).isoformat(),
        parameters={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
        sequence_sha256={pid:sha(r['sequence'].encode()) for pid,r in records.items()},api='RCSB Search/Data; experimental structures only',
        annotation_claim='Identical sequences, identical aligned regions and homolog templates remain distinct; no organism identity inferred',
        selected_proteins=len(selected),total_proteins=len(records))
    manifest_path.write_text(json.dumps(manifest,indent=2))
    downloaded={}
    with (args.output/'structures.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,FIELDS);writer.writeheader()
        for i,(pid,record) in enumerate(records.items(),1):
            base=dict(protein_id=pid,protein_accession=record['accession'],cluster=members.get(pid,''))
            if pid not in selected:writer.writerow(dict(base,status='not_assessed'));continue
            sequence=record['sequence']
            if len(sequence)<25:writer.writerow(dict(base,status='not_assessed_short_sequence',notes='RCSB sequence search requires at least 25 residues'));continue
            if 'J' in sequence:
                writer.writerow(dict(base,status='not_assessed_unsupported_residues',notes='J is outside the documented RCSB query alphabet; not silently replaced'));continue
            LOG.info('[%s/%s] %s',i,len(records),pid)
            try:
                key=sha(sequence.encode())
                if key in failures:raise ValueError(failures[key])
                if key not in seen:seen[key]=find(sequence,client,args)
                matches,total=seen[key]
                if not matches:
                    writer.writerow(dict(base,status='no_qualifying_match',query_results_total=total,query_results_truncated=total>args.max_hits));continue
                for match in matches:
                    row={k:v for k,v in match.items() if not k.startswith('_')}
                    confirmed=bool(record['accession'] and any(ref.get('database_accession')==record['accession'] for ref in match['_references']))
                    writer.writerow(dict(base,status='matched',accession_confirmed=confirmed,**row))
                    if args.download and match['pdb_id'] not in downloaded:
                        folder=args.output/'mmcif';folder.mkdir(exist_ok=True);file=folder/(match['pdb_id']+'.cif')
                        # Coordinate download is a separate, optional read request.
                        if file.is_file() and not args.force and previous.get('download_sha256',{}).get(match['pdb_id'])!=sha(file.read_bytes()):
                            raise ValueError(f'Unverified/changed coordinate file: {file}; use --force or another output')
                        if not file.is_file() or args.force:
                            time.sleep(1/args.requests_per_second)
                            with urlopen(Request(match['coordinate_url'],headers={'User-Agent':'MAB-EET-StructureLookup/1.0'}),timeout=args.timeout) as response:raw=response.read()
                            if not raw.lstrip().startswith(b'data_'):raise ValueError('Coordinate download is not a recognizable mmCIF file')
                            file.write_bytes(raw)
                        downloaded[match['pdb_id']]=sha(file.read_bytes())
            except (ValueError,KeyError,OSError,URLError) as exc:
                failures[sha(sequence.encode())]=str(exc)
                errors+=1;LOG.error('%s: %s',pid,exc);writer.writerow(dict(base,status='lookup_error',notes=str(exc)))
            f.flush()
    manifest.update(status='completed_with_errors' if errors else 'complete',errors=errors,network_requests=client.requests,
        cached_requests=client.reused,unique_sequence_queries=len(seen),download_sha256=downloaded,
        output_sha256=sha((args.output/'structures.csv').read_bytes()),completed_utc=datetime.now(timezone.utc).isoformat())
    manifest_path.write_text(json.dumps(manifest,indent=2))
    return 2 if errors else 0


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--input',type=Path,required=True,help='Protein FASTA or folder; metadata/sequence requests are sent to RCSB')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--membership',type=Path,help='Existing protein_id/cluster TSV')
    p.add_argument('--focus-families',type=Path,help='Generated family triage CSV; look up focused families only')
    p.add_argument('--representatives',action='store_true',help='Assess only the longest sequence per selected family; no propagation to other members')
    p.add_argument('--max-proteins',type=int,default=0,help='Pilot limit, 0 for all selected proteins')
    p.add_argument('--min-identity',type=float,default=.9,help='Aligned sequence identity fraction; lower explicitly for broader homolog templates')
    p.add_argument('--min-query-coverage',type=float,default=.7)
    p.add_argument('--evalue',type=float,default=1e-5)
    p.add_argument('--max-hits',type=int,default=20,help='Candidates per unique query; truncation is reported')
    p.add_argument('--requests-per-second',type=float,default=1)
    p.add_argument('--timeout',type=float,default=30)
    p.add_argument('--retries',type=int,default=3)
    p.add_argument('--download',action='store_true',help='Download unique matched PDB entry mmCIF files')
    mode=p.add_mutually_exclusive_group();mode.add_argument('--resume',action='store_true');mode.add_argument('--force',action='store_true')
    args=p.parse_args(argv);logging.basicConfig(level=logging.INFO,format='%(levelname)s %(message)s')
    try:return run(args)
    except (ValueError,OSError,KeyError) as exc:LOG.error('%s',exc);return 2


if __name__=='__main__':sys.exit(main())
