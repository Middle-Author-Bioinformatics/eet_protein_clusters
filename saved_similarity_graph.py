"""Read a complete saved protein graph or a clearly labeled exported preview.

The fallback never reconstructs unexported alignments, reruns tools, or changes
source files. Full membership supplies sequence mapping; preview TSVs supply
only the alignments that actually survived the earlier HTML export limits.
"""
from contextlib import contextmanager
import csv
import hashlib
import math
import json
from pathlib import Path
import sqlite3

PREVIEW_FILES = ['membership.tsv', 'protein_network_nodes.tsv', 'protein_network_edges.tsv']


def has_preview(folder):
    return all((Path(folder)/name).is_file() for name in PREVIEW_FILES)


def sha256(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def fingerprint(folder):
    folder=Path(folder)
    db=folder/'work/proteins.sqlite'
    files=[db] if db.is_file() else [folder/name for name in PREVIEW_FILES]
    return {str(path.resolve()):sha256(path) for path in files}


def table(path, required):
    with path.open(encoding='utf-8-sig',newline='') as stream:
        reader=csv.DictReader(stream,delimiter='\t')
        if not set(required)<=set(reader.fieldnames or []):
            raise ValueError(f'{path}: expected columns {required}')
        for line,row in enumerate(reader,2):
            if None in row or any(not row.get(k) for k in required):
                raise ValueError(f'{path}:{line}: missing/malformed required values')
            yield row


@contextmanager
def open_graph(folder):
    folder=Path(folder).resolve();path=folder/'work/proteins.sqlite'
    if path.is_file():
        with sqlite3.connect(path.as_uri()+'?mode=ro',uri=True) as db:
            info=dict(source_scope='complete_saved_graph',complete_similarity_available=True)
            recovered=folder/'work/rebuild_manifest.json'
            if recovered.is_file():
                history=json.loads(recovered.read_text())
                info.update(work_rebuild_manifest_sha256=sha256(recovered),
                            recovered_graph_software=history.get('software',{}),
                            original_partition_preserved=True)
            yield db,info
        return
    if not has_preview(folder):
        raise ValueError(f'No saved similarity data at {folder}: expected work/proteins.sqlite or '+', '.join(PREVIEW_FILES))
    # A temporary in-memory index keeps the same validation/aggregation path as
    # SQLite. This is a preview graph, explicitly never a replacement database.
    with sqlite3.connect(':memory:') as db:
        db.executescript('''CREATE TABLE proteins(n INTEGER PRIMARY KEY,original TEXT UNIQUE);
          CREATE TABLE membership(n INTEGER PRIMARY KEY,cluster TEXT);
          CREATE TABLE edges(a INTEGER,b INTEGER,identity_percent REAL,coverage_a REAL,coverage_b REAL,
          PRIMARY KEY(a,b)) WITHOUT ROWID;''')
        proteins={}
        for row in table(folder/'membership.tsv',['protein_id','cluster']):
            pid=row['protein_id']
            if pid in proteins:raise ValueError(f'Duplicate membership protein: {pid}')
            n=len(proteins)+1;proteins[pid]=(n,row['cluster'])
            db.execute('INSERT INTO proteins VALUES(?,?)',(n,pid));db.execute('INSERT INTO membership VALUES(?,?)',(n,row['cluster']))
        mapped={};seen=set()
        for row in table(folder/'protein_network_nodes.tsv',['id','protein_id','cluster']):
            pid=row['protein_id'];node_id=row['id']
            if pid not in proteins or proteins[pid][1]!=row['cluster']:
                raise ValueError(f'Exported network node disagrees with membership: {pid}')
            if node_id in mapped or pid in seen:raise ValueError(f'Duplicate exported node/sequence: {pid}')
            mapped[node_id]=proteins[pid][0];seen.add(pid)
        for row in table(folder/'protein_network_edges.tsv',['source','target','identity_percent','coverage_a','coverage_b']):
            if row['source'] not in mapped or row['target'] not in mapped:
                raise ValueError('Exported edge endpoint missing from protein_network_nodes.tsv')
            a,b=mapped[row['source']],mapped[row['target']]
            if a==b:raise ValueError('Exported preview unexpectedly contains a self edge')
            identity,ca,cb=(float(row[k]) for k in ['identity_percent','coverage_a','coverage_b'])
            if not all(math.isfinite(x) for x in [identity,ca,cb]) or not 0<=identity<=100 or not 0<=ca<=1 or not 0<=cb<=1:
                raise ValueError('Invalid exported alignment identity/coverage')
            if a>b:a,b,ca,cb=b,a,cb,ca
            try:db.execute('INSERT INTO edges VALUES(?,?,?,?,?)',(a,b,identity,ca,cb))
            except sqlite3.IntegrityError as exc:raise ValueError('Duplicate protein pair in exported preview') from exc
        edges=db.execute('SELECT COUNT(*) FROM edges').fetchone()[0]
        notice=(f'Full SQLite similarity graph is missing. Using the exported network preview: '
                f'{len(seen)}/{len(proteins)} proteins have preview node records; {edges} saved alignment edges. '
                'All sequence dots come from the annotation CSVs. Unexported alignments are unavailable; '
                'missing links do not establish dissimilarity.')
        yield db,dict(source_scope='exported_preview',complete_similarity_available=False,
                      source_notice=notice,preview_proteins=len(seen),membership_proteins=len(proteins),preview_edges=edges)
