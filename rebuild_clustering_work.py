"""Rebuild the full similarity cache while preserving saved MCL membership.

Only DIAMOND all-versus-all search and graph construction may run. No MCL,
NR annotation, domain profiling, alignment, HMM or tree programs are invoked.
"""
from argparse import Namespace
import csv
from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import sqlite3
import tempfile
import sys

from common import LOG, command, dump, normalize, sha256, signature, stage_reusable, mark_stage
import cluster_proteins as cp


def read_members(path):
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream,delimiter='\t')
        if not {'protein_id','cluster'}<=set(reader.fieldnames or []):
            raise ValueError(f'{path}: expected protein_id and cluster columns')
        rows={}
        for row in reader:
            pid=row.get('protein_id')
            if not pid or pid in rows or not row.get('cluster') or None in row:
                raise ValueError(f'{path}: malformed or duplicate membership')
            rows[pid]=row
    if not rows:raise ValueError('Cannot recover an empty clustering partition')
    return rows


def validated_source(input_faa, clustering):
    manifest_path=clustering/'manifest.json'
    if not manifest_path.is_file():
        raise ValueError(f'Missing original clustering manifest: {manifest_path}; cannot recover its search settings safely')
    original=json.loads(manifest_path.read_text())
    if not input_faa.is_file() or sha256(input_faa)!=original.get('input_sha256'):
        raise ValueError('Recovery FASTA must match the original clustering input SHA256; use the original .faa/.faa.gz. '
                         'Changed inputs require a new pipeline run, not cache recovery.')
    for name in ['membership.tsv','id_mapping.tsv']:
        expected=original.get('output_sha256',{}).get(name)
        path=clustering/name
        if not expected or not path.is_file() or sha256(path)!=expected:
            raise ValueError(f'{path}: missing/changed original mapping; refusing to relabel existing families')
    return original,read_members(clustering/'membership.tsv')


def search_key(normalized, software, params):
    return signature(dict(input=sha256(normalized),diamond=software,evalue=params.evalue,
        sensitivity=params.sensitivity,threads=params.threads,block_size=params.block_size,max_targets=0,max_hsps=1))


def rebuild(input_faa, clustering, threads=8, tmpdir=None):
    input_faa,clustering=Path(input_faa).resolve(),Path(clustering).resolve()
    if threads<1:raise ValueError('Recovery threads must be >=1')
    original,members=validated_source(input_faa,clustering)
    settings=original['parameters']
    needed=['evalue','min_identity','min_coverage','sensitivity','weight','evalue_cap','block_size','threads']
    if any(key not in settings for key in needed):
        raise ValueError(f'Original clustering manifest lacks required settings: {needed}')
    params=Namespace(**{key:settings[key] for key in needed},tmpdir=tmpdir)
    old_params=Namespace(**vars(params))
    params.threads=threads
    root_work=clustering/'work'
    manifest=dict(tool='rebuild_clustering_work',schema=1,status='running',
        started_utc=datetime.now(timezone.utc).isoformat(),input_sha256=sha256(input_faa),
        original_manifest_sha256=sha256(clustering/'manifest.json'),parameters=vars(params),
        commands=[],software={},membership_sha256=sha256(clustering/'membership.tsv'),
        id_mapping_sha256=sha256(clustering/'id_mapping.tsv'),
        preserved_analyses=['MCL memberships','cluster FASTAs','NR','domains','alignments','HMMs','trees'],
        interpretation='Complete saved similarity graph from the original search/filter settings; original MCL partition retained without reclustering.')
    manifest['parameters']={k:str(v) if isinstance(v,Path) else v for k,v in manifest['parameters'].items()}
    # Build in a sibling directory, so interruption leaves current work/results intact.
    with tempfile.TemporaryDirectory(prefix='.work-rebuild-',dir=clustering) as temporary:
        params.output=Path(temporary)  # DIAMOND progress must never replace the original clustering manifest.
        stage=Path(temporary)/'work';stage.mkdir()
        normalized=stage/'proteins.faa';mapping=stage/'id_mapping.rebuilt.tsv'
        db,total=normalize([('',input_faa)],normalized,stage/'proteins.sqlite',mapping)
        try:
            if sha256(mapping)!=manifest['id_mapping_sha256']:
                raise ValueError('Rebuilt protein mapping differs from the saved mapping; no original files changed')
            actual={pid:(n,internal,length) for n,internal,pid,length in db.execute('SELECT n,internal,original,length FROM proteins')}
            if set(actual)!=set(members):
                raise ValueError('Original FASTA and saved memberships contain different protein IDs')
            db.execute('CREATE TABLE membership(n INTEGER PRIMARY KEY,cluster TEXT)')
            for pid,row in members.items():
                n,internal,length=actual[pid]
                if (row.get('internal_id') and row['internal_id']!=internal) or (row.get('length_aa') and int(row['length_aa'])!=length):
                    raise ValueError(f'{pid}: saved membership ID/length disagrees with original sequence')
                db.execute('INSERT INTO membership VALUES(?,?)',(n,row['cluster']))
            db.commit()
            hits=stage/'diamond_hits.tsv'
            custom=settings.get('hits')
            if custom:
                source=Path(custom)
                if not source.is_file() or sha256(source)!=original.get('hits_sha256'):
                    raise ValueError('Original clustering used custom --hits, now missing/changed. Restore that file; '
                                     'DIAMOND cannot silently replace a custom similarity source.')
                shutil.copy2(source,hits)
                manifest.update(search_reused=True,search_source='original_custom_hits')
                manifest['software']['diamond']='not_used_custom_hits'
            else:
                source=root_work/'diamond_hits.tsv';stamp=root_work/'diamond.stage.json'
                old_diamond=original.get('software',{}).get('diamond')
                reuse_key=search_key(normalized,old_diamond,old_params) if old_diamond else None
                resources=dict(threads=old_params.threads,block_size=old_params.block_size)
                reused=bool(reuse_key and stage_reusable(stamp,reuse_key,[source],True))
                history_path=root_work/'rebuild_manifest.json'
                if not reused and history_path.is_file():
                    history=json.loads(history_path.read_text())
                    same=(history.get('status')=='complete' and history.get('input_sha256')==manifest['input_sha256']
                          and history.get('original_manifest_sha256')==manifest['original_manifest_sha256']
                          and all(history.get('parameters',{}).get(k)==settings[k] for k in needed if k!='threads'))
                    candidate=history.get('search_stage_key')
                    if same and candidate and stage_reusable(stamp,candidate,[source],True):
                        reused=True;reuse_key=candidate;old_diamond=history['software']['diamond']
                        resources=history['search_resource_settings']
                if reused:
                    LOG.info('Recovery: reusing checksum-validated saved all-versus-all alignments')
                    shutil.copy2(source,hits)
                    manifest['software']['diamond']=old_diamond
                    # This reused stage has the original (possibly different) resource settings.
                    key=reuse_key
                else:
                    LOG.info('Recovery: running protein-versus-protein DIAMOND; downstream analyses are skipped')
                    manifest['software']['diamond']=cp.tool_version('diamond','version')
                    cp.diamond_search(params,normalized,stage,hits,manifest)
                    key=search_key(normalized,manifest['software']['diamond'],params)
                manifest['search_stage_key']=key
                mark_stage(stage/'diamond.stage.json',key,[hits])
                manifest.update(search_reused=reused,search_source='validated_raw_cache' if reused else 'diamond_all_versus_all',
                    search_resource_settings=resources if reused else dict(threads=params.threads,block_size=params.block_size))
            stats=cp.build_graph(db,hits,stage/'edges.abc',params,internal=not custom)
            manifest['counts']=dict(proteins=total,clusters=len({row['cluster'] for row in members.values()}),**stats)
        finally:
            db.close()
            if sys.exc_info()[0] is not None:
                failure=dict(manifest,status='failed',error=str(sys.exc_info()[1]))
                for name in ['diamond_makedb.log','diamond_blastp.log']:
                    if (stage/name).is_file():shutil.copy2(stage/name,clustering/('rebuild_failed_'+name))
                dump(clustering/'work_rebuild_failed.json',failure)
        # Restore standard names needed by report tools, without rewriting membership/FASTAs.
        groups=defaultdict(list)
        for pid,row in members.items():groups[row['cluster']].append(actual[pid][1])
        (stage/'mcl_clusters.tsv').write_text(''.join('\t'.join(group)+'\n' for group in groups.values()))
        manifest.update(status='complete',completed_utc=datetime.now(timezone.utc).isoformat(),
            output_sha256={name:sha256(stage/name) for name in ['proteins.sqlite','diamond_hits.tsv','edges.abc','proteins.faa']})
        dump(stage/'rebuild_manifest.json',manifest)
        backup=None
        if root_work.exists() or root_work.is_symlink():
            backup=clustering/('.work-before-rebuild-'+Path(temporary).name.removeprefix('.work-rebuild-'))
            root_work.rename(backup)
        try:stage.rename(root_work)
        except BaseException:
            if backup is not None:backup.rename(root_work)
            raise
        manifest['previous_work_backup']=str(backup) if backup else None
        dump(clustering/'work_rebuild_manifest.json',manifest)
    LOG.info('Recovered %s; original cluster assignments and downstream analyses preserved',root_work/'proteins.sqlite')
    return manifest
