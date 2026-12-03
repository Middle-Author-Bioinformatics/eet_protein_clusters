"""Import experimental-structure lookup results without transferring function."""
import csv
from collections import defaultdict
import math
from pathlib import Path
import re


def attach(nodes, prepared, path):
    known={row['protein_id']:data['cluster'] for _,_,data,_ in prepared for row in data['proteins']}
    groups=defaultdict(list)
    for pid,cluster in known.items():groups[cluster].append(pid)
    records={};statuses={}
    if path:
        with Path(path).open(encoding='utf-8-sig',newline='') as stream:
            reader=csv.DictReader(stream)
            if not {'protein_id','status','pdb_id','match_type','sequence_identity','query_coverage'}<=set(reader.fieldnames or []):
                raise ValueError('Structure CSV must be the output of find_pdb_structures.py')
            for row in reader:
                pid=row['protein_id']
                if None in row or pid not in known:raise ValueError(f'Structure result has unknown/malformed protein: {pid}')
                statuses.setdefault(pid,set()).add(row['status'])
                if row['status']!='matched':continue
                if not re.fullmatch('[A-Za-z0-9_]{4,20}',row['pdb_id']):raise ValueError('Invalid structure identifier')
                if row['match_type'] not in {'identical_full_sequence','identical_aligned_region','homolog_template'}:
                    raise ValueError('Unknown structure match class')
                for key in ['sequence_identity','query_coverage']:
                    value=float(row[key])
                    if not math.isfinite(value) or not 0<=value<=1:raise ValueError('Invalid structure identity/coverage')
                item={k:row.get(k,'') for k in ['pdb_id','entity_id','chains','match_type','sequence_identity','query_coverage','resolution_angstrom']}
                records.setdefault(pid,[]).append(item)
    for node in nodes:
        pids=groups[node['cluster']]
        matched={pid:records[pid] for pid in pids if pid in records}
        node['structure_assessed_proteins']=sum(bool(statuses.get(pid,set())&{'matched','no_qualifying_match'}) for pid in pids)
        node['structure_identical_proteins']=sum(any(r['match_type']=='identical_full_sequence' for r in rows) for rows in matched.values())
        node['structure_template_proteins']=sum(any(r['match_type']!='identical_full_sequence' for r in rows) for rows in matched.values())
        node['structure_error_proteins']=sum('lookup_error' in statuses.get(pid,set()) for pid in pids)
        node['structure_matches']=[dict(r,protein_id=pid) for pid,rows in matched.items() for r in rows][:20]
        node['structure_matches_truncated']=sum(len(rows) for rows in matched.values())>20
    return records,statuses
