#!/usr/bin/env python3
"""Offline family evidence and retained protein-pair similarity, without API calls.

Invoked by predict_cluster_annotations.py, including --report-only. Standard
library only. Motifs are sequence matches, not measured heme occupancy.
"""
from collections import Counter
from contextlib import nullcontext

from sparse_network import BalancedEdges
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3

from cluster_annotation_votes import SURFACE_MODELS, clean, frequencies, MISSING
from saved_similarity_graph import has_preview, fingerprint, open_graph
from family_triage import apply as apply_triage, read_decisions, FIELDS as TRIAGE_FIELDS
from structure_evidence import attach as attach_structures

REPORT_VERSION = 2
NODE_FIELDS = ['screening_decision','focus','decision_source','decision_reason','cluster', 'n_proteins', 'predicted_gene', 'predicted_product', 'annotation_group',
               'candidate_status', 'status_reason', 'surface_domain', 'surface_proteins',
               'heme_protein', 'heme_proteins', 'heme_motifs_median', 'heme_motifs_min',
               'heme_motifs_max', 'heme_surface_same_protein', 'g5_context_proteins',
               'sortase_machinery_proteins', 'prevalent_domains', 'notes']
EDGE_FIELDS = ['source', 'target', 'protein_pairs', 'mean_identity', 'min_identity', 'max_identity',
               'min_pair_coverage', 'proteins_source', 'proteins_target', 'fraction_source', 'fraction_target']


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def resolve_clustering(folder, input_parent):
    """Accept a clustering folder, pipeline root, work folder or exact database.

    Never fall back to another dataset when an explicit path is wrong.
    """
    explicit = folder is not None
    base = Path(folder).expanduser().resolve() if explicit else Path(input_parent).resolve()/'clustering'
    candidates = [base/'work/proteins.sqlite', base/'clustering/work/proteins.sqlite']
    if base.name == 'work':
        candidates.append(base/'proteins.sqlite')
    if base.name == 'proteins.sqlite':
        candidates.insert(0, base)
    for path in candidates:
        try:
            if path.is_file():
                return path.parent.parent
        except PermissionError as exc:
            raise ValueError(f'Cannot access saved protein graph: {path}; check directory/file read permissions') from exc
    for candidate in [base,base/'clustering',base.parent if base.name=='work' else base]:
        if has_preview(candidate):
            return candidate
    if explicit:
        raise ValueError(f'Missing saved protein graph: {candidates[0]}. '
                         f'--clustering resolved to {base}. Check EET_RUN (it may be unset/stale), '
                         'and supply the clustering folder or pipeline root containing work/proteins.sqlite or the exported membership/network TSVs. '
                         'No searches or API requests were made.')
    return None


def rules_from(path=None):
    path = Path(path or Path(__file__).with_name('cluster_report_rules.json'))
    rules = json.loads(path.read_text())
    if rules.get('schema') != 1:
        raise ValueError('Report rules must use schema 1')
    for key in ['category_min_fraction', 'deprioritize_min_fraction', 'prevalent_domain_min_fraction']:
        value = rules[key]
        if not isinstance(value, (float, int)) or not math.isfinite(value) or not 0 < value <= 1:
            raise ValueError(f'Invalid report rule {key}; use 0 < fraction <= 1')
    if rules['deprioritize_min_fraction'] < rules['category_min_fraction']:
        raise ValueError('Deprioritization fraction must be >= category fraction')
    ids = set()
    for category in rules['categories']:
        if category['id'] in ids or category['id'] in {'mixed', 'unresolved'}:
            raise ValueError('Report category IDs must be unique and not reserved')
        ids.add(category['id'])
        if not re.fullmatch(r'#[0-9a-fA-F]{6}', category['color']) or not isinstance(category['deprioritize'], bool):
            raise ValueError('Report categories need a hex color and boolean deprioritize')
        for key in ['product_pattern', 'domain_pattern']:
            if not category[key]:
                raise ValueError(f'Empty {key} would match everything')
            try:
                re.compile(category[key], re.I)
            except re.error as exc:
                raise ValueError(f'Invalid category regex {category["id"]}.{key}: {exc}') from exc
    re.compile(rules['cytochrome_domain_pattern'], re.I)
    for accession, item in rules.get('surface_models', {}).items():
        if not isinstance(item.get('aliases'), list) or item.get('category') not in {'binding', 'context', 'machinery'}:
            raise ValueError(f'Invalid surface rule {accession}')
        if not item.get('name') or not all(isinstance(s, str) and s.strip() for s in item['aliases']):
            raise ValueError(f'Invalid surface model name/aliases: {accession}')
    return rules, dict(path=str(path.resolve()), sha256=digest(path))


def matched_surface(domains, rules):
    models = dict(SURFACE_MODELS)
    for accession, item in rules.get('surface_models', {}).items():
        models[accession] = (item['name'], item['category'], item['aliases'])
    found = set()
    for part in domains:
        accessions = {'PF'+digits for digits in re.findall(r'\b(?:pfam|PF)(\d{5})(?:\.\d+)?\b', part, re.I)}
        # Native CDD IDs and exact names can be configured without relabeling hits.
        identifiers = set(re.findall(r'\[([^\]]+)\]', part))
        name = re.sub(r'\s*\[[^\]]*\]\s*$', '', part).strip().casefold()
        for accession, (_, category, aliases) in models.items():
            if accession in accessions or accession in identifiers or name in {a.casefold() for a in aliases}:
                found.add(category)
    return found


def metrics(data, prediction, rules):
    rows = data['proteins']; n = len(rows)
    counts = Counter(); surface = context = machinery = heme_surface = 0
    motifs = []
    category_counts = Counter(); concordant = Counter(); conflicting = 0
    cytochrome_domains = 0
    compiled = [(c, re.compile(c['product_pattern'], re.I), re.compile(c['domain_pattern'], re.I))
                for c in rules['categories']]
    heme_domain_pattern = re.compile(rules['cytochrome_domain_pattern'], re.I)
    for row in rows:
        domains = {clean(d) for d in row['domains'].split('|') if clean(d)}
        counts.update(domains)
        classes = matched_surface(domains, rules)
        surface += 'binding' in classes; context += 'context' in classes; machinery += 'machinery' in classes
        if 'heme_motif_count' in row:
            motifs.append(row['heme_motif_count'])
            heme_surface += row['heme_motif_count'] > 0 and 'binding' in classes
        domain_text = '|'.join(sorted(domains))
        cytochrome_domains += bool(heme_domain_pattern.search(domain_text))
        matches = []
        for category, product_pattern, domain_pattern in compiled:
            p = bool(product_pattern.search(row['top_nr_product']))
            d = bool(domain_pattern.search(domain_text))
            if p or d:
                matches.append(category['id'])
            if p and d:
                concordant[category['id']] += 1
        # The generic cytochrome class is not a conflict with a specific redox class.
        if len(matches) > 1 and 'cytochrome' in matches:
            matches.remove('cytochrome')
        if len(matches) == 1:
            category_counts[matches[0]] += 1
        elif len(matches) > 1:
            conflicting += 1
    assigned = [c for c in rules['categories'] if category_counts[c['id']]/n >= rules['category_min_fraction']]
    category = assigned[0] if len(assigned) == 1 else None
    group = category['label'] if category else ('Mixed functional evidence' if category_counts or conflicting else 'Unresolved / uncharacterized')
    group_id = category['id'] if category else ('mixed' if category_counts or conflicting else 'unresolved')
    available = len(motifs) == n
    ordered = sorted(motifs)
    median = (ordered[(n-1)//2]+ordered[n//2])/2 if available else None
    status = 'retain_unresolved'
    reason = 'Insufficient concordant evidence to deprioritize; retained for review.'
    if heme_surface:
        status = 'prioritize_surface_heme'
        reason = f'{heme_surface}/{n} proteins have canonical CXXCH motifs and registered binding domains in the same protein.'
    elif category and category['id'] == 'eet_annotation':
        status = 'review_eet_annotation'
        reason = 'EET/metal-reduction family annotation; direct EET involvement remains a hypothesis.'
    elif (category and category['deprioritize'] and available and not cytochrome_domains
          and concordant[category['id']]/n >= rules['deprioritize_min_fraction']):
        status = 'deprioritized_alternative'
        reason = (f"{concordant[category['id']]}/{n} proteins have concordant NR product + domain evidence for "
                  f"{category['label']}; no detected registered heme+surface combination or cytochrome-family domain. "
                  'Deprioritized for the direct EET marker screen, not proof of biological noninvolvement.')
    elif category and category['id'] in {'nitrogen_redox', 'dmso_tmao', 'sulfur_redox'}:
        status = 'review_alternative_redox'
        reason = 'Specific alternative redox annotation; review separately rather than discard automatically.'
    elif category:
        status = 'review_function'
        reason = 'Functional group assigned from observed product/domain evidence; no exclusion criterion met.'
    domain_counts = [dict(name=d, proteins=k, fraction=k/n) for d, k in sorted(counts.items(), key=lambda x: (-x[1], x[0]))]
    prevalent = [d for d in domain_counts if d['fraction'] >= rules['prevalent_domain_min_fraction']]
    nohit = sum(clean(r['top_nr_product']).casefold() in MISSING or bool(re.search(r'\b(hypothetical|uncharacterized)\b', r['top_nr_product'], re.I)) for r in rows)
    return dict(cluster=data['cluster'], n_proteins=n,
                predicted_gene=prediction.get('predicted_gene', ''), predicted_product=prediction.get('predicted_product', ''),
                notes=prediction.get('notes', ''), annotation_group=group, group=group_id,
                color=category['color'] if category else ('#68737d' if group_id == 'mixed' else '#a3abb1'),
                candidate_status=status, status_reason=reason,
                separate_function_review=bool(category and category.get('review_separately')
                    and concordant[category['id']]/n>=rules['category_min_fraction'] and not cytochrome_domains),
                surface_domain='Yes' if surface else 'No', surface_proteins=surface,
                heme_protein=('Yes' if any(motifs) else 'No') if available else 'Unavailable',
                heme_proteins=sum(v > 0 for v in motifs) if available else None,
                heme_motifs_median=median, heme_motifs_min=min(motifs) if available else None,
                heme_motifs_max=max(motifs) if available else None,
                heme_surface_same_protein=heme_surface if available else None,
                g5_context_proteins=context, sortase_machinery_proteins=machinery,
                prevalent_domains=' | '.join(f"{d['name']} ({d['proteins']}/{n})" for d in prevalent),
                domains=domain_counts, product_counts=frequencies(r['top_nr_product'] for r in rows),
                category_counts=dict(category_counts), concordant_counts=dict(concordant), conflicting_rows=conflicting,
                cytochrome_domain_proteins=cytochrome_domains, uninformative_nr_proteins=nohit)


def read_predictions(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if not {'cluster', 'predicted_gene', 'predicted_product', 'notes'} <= set(reader.fieldnames or []):
            raise ValueError(f'{path}: not a cluster prediction CSV')
        result = {}
        for row in reader:
            if None in row or not row['cluster'] or row['cluster'] in result or any(v is None for v in row.values()):
                raise ValueError(f'{path}: malformed/duplicate prediction cluster')
            result[row['cluster']] = row
        return result


def select_graph(db, prepared):
    """Validate exact protein-to-family mappings before either graph is exported."""
    fields = {r[1] for r in db.execute('PRAGMA table_info(edges)')}
    if not {'a', 'b', 'identity_percent', 'coverage_a', 'coverage_b'} <= fields:
        raise ValueError('Saved graph lacks protein identities/coverage; refresh network_reports.py --clustering using validated saved alignments')
    db.execute('CREATE TEMP TABLE expected(protein_id TEXT PRIMARY KEY, cluster TEXT)')
    db.executemany('INSERT INTO expected VALUES(?,?)',
                   ((r['protein_id'], d['cluster']) for _, _, d, _ in prepared for r in d['proteins']))
    missing = db.execute('SELECT e.protein_id FROM expected e LEFT JOIN proteins p ON p.original=e.protein_id LEFT JOIN membership m ON m.n=p.n WHERE p.n IS NULL OR m.cluster IS NULL OR m.cluster!=e.cluster LIMIT 1').fetchone()
    extra = db.execute('SELECT p.original FROM proteins p JOIN membership m ON m.n=p.n WHERE m.cluster IN (SELECT cluster FROM expected) AND p.original NOT IN (SELECT protein_id FROM expected) LIMIT 1').fetchone()
    if missing or extra:
        raise ValueError(f'Protein/cluster mapping differs between CSVs and saved MCL graph: {(missing or extra)[0]}')
    db.execute('CREATE TEMP TABLE selected AS SELECT p.n,e.cluster FROM proteins p JOIN expected e ON p.original=e.protein_id')
    db.execute('CREATE UNIQUE INDEX temp.selected_n ON selected(n)')



def similarity_edges(folder, prepared, nodes, min_identity):
    """Read the complete MCL input graph, not a sampled HTML preview.

    SQL temp tables avoid O(number of protein pairs) Python memory. The existing
    graph contains one selected HSP per undirected pair after search filters.
    Means cover only observed retained pairs, not missing alignments/orthologues.
    """
    if folder is None:
        return [], dict(available=False, reason='No clustering/work/proteins.sqlite supplied or found; sequence-similarity layout unavailable.')
    folder = Path(folder).resolve(); path = folder/'work/proteins.sqlite'
    if not path.is_file() and not has_preview(folder):
        raise ValueError(f'Missing protein graph or exported preview: {folder}; omit --clustering for an annotation-only report.')
    provenance = dict(available=True, path=str(path), min_identity=min_identity,
                      metric='Unweighted mean identity over retained between-member protein pairs (selected HSP per pair); not ANI or genome-wide AAI',
                      layout='One node per unchanged MCL cluster; schematic similarity springs; no calibrated spatial distances')
    manifest_path = folder/'manifest.json'
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        provenance.update(clustering_manifest_sha256=digest(manifest_path),
                          original_search_parameters=manifest.get('parameters', {}),
                          software=manifest.get('software', {}))
        recorded = manifest.get('output_sha256', {}).get('membership.tsv')
        if recorded and (not (folder/'membership.tsv').is_file() or digest(folder/'membership.tsv') != recorded):
            raise ValueError('Clustering membership.tsv changed since its manifest; refusing stale similarity mapping')
    source_before = fingerprint(folder)
    with open_graph(folder) as (db,source_info):
        provenance.update(source_info)
        select_graph(db, prepared)
        db.execute('''CREATE TEMP VIEW cross_edges AS
            SELECT CASE WHEN x.cluster<y.cluster THEN x.cluster ELSE y.cluster END source,
                   CASE WHEN x.cluster<y.cluster THEN y.cluster ELSE x.cluster END target,
                   CASE WHEN x.cluster<y.cluster THEN e.a ELSE e.b END pa,
                   CASE WHEN x.cluster<y.cluster THEN e.b ELSE e.a END pb,
                   e.identity_percent identity_percent, MIN(e.coverage_a,e.coverage_b) coverage
            FROM main.edges e JOIN selected x ON x.n=e.a JOIN selected y ON y.n=e.b
            WHERE x.cluster!=y.cluster''')
        query = '''SELECT source,target,COUNT(*),AVG(identity_percent),MIN(identity_percent),MAX(identity_percent),
                   MIN(coverage),COUNT(DISTINCT pa),COUNT(DISTINCT pb)
                   FROM cross_edges WHERE identity_percent>=? GROUP BY source,target ORDER BY source,target'''
        sizes = {d['cluster']:d['n_proteins'] for d in nodes}
        edges = []
        for a,b,k,mean,low,high,cov,na,nb in db.execute(query, (min_identity,)):
            if not all(math.isfinite(v) for v in [mean,low,high,cov]) or not 0 <= low <= high <= 100 or not 0 <= cov <= 1:
                raise ValueError('Invalid numeric protein graph edge')
            edges.append(dict(source=a, target=b, protein_pairs=k, mean_identity=mean, min_identity=low,
                              max_identity=high, min_pair_coverage=cov, proteins_source=na, proteins_target=nb,
                              fraction_source=na/sizes[a], fraction_target=nb/sizes[b]))
        provenance['within_cluster_pairs'] = db.execute('SELECT COUNT(*) FROM main.edges e JOIN selected x ON x.n=e.a JOIN selected y ON y.n=e.b WHERE x.cluster=y.cluster').fetchone()[0]
    if source_before != fingerprint(folder):
        raise ValueError('Saved similarity data changed during report generation; retry with stable files')
    provenance['source_sha256'] = source_before
    if path.is_file():
        provenance['database_sha256'] = source_before[str(path.resolve())]
    return edges, provenance


SEQUENCE_FIELDS = ['protein_id', 'cluster', 'top_nr_product', 'top_nr_taxon',
                   'heme_motif_count', 'surface_domain', 'domains', 'predicted_gene', 'predicted_product']
SEQUENCE_EDGE_FIELDS = ['source', 'target', 'identity_percent', 'coverage_a', 'coverage_b']


def sequence_nodes(prepared, rules):
    result = []
    for _, _, data, _ in prepared:
        for row in data['proteins']:
            domains = sorted({clean(d) for d in row['domains'].split('|') if clean(d)})
            classes = matched_surface(domains, rules)
            result.append(dict(protein_id=row['protein_id'], cluster=data['cluster'],
                               top_nr_product=row['top_nr_product'], top_nr_taxon=row['top_nr_taxon'],
                               domains=domains, surface_domain='Yes' if 'binding' in classes else 'No',
                               heme_motif_count=row.get('heme_motif_count'),
                               g5_context='context' in classes, sortase_machinery='machinery' in classes))
    return result


def sequence_edges(folder, prepared, min_identity, maximum, *, mode='all', neighbors=5, display_identity=None, full_csv=None):
    if display_identity is None:display_identity=min_identity
    if mode not in {'balanced','all'} or neighbors<1 or not math.isfinite(display_identity) or not 0<=display_identity<=100:
        raise ValueError('Use sequence network balanced/all, neighbors >=1 and identity 0..100')
    if folder is None:
        if full_csv is not None:Path(full_csv).write_text(csv_text([],SEQUENCE_EDGE_FIELDS))
        return [], dict(available=False, total_edges=0, eligible_edges=0, embedded_edges=0, truncated=False,
                        display_mode=mode,neighbors=neighbors,min_identity=display_identity,
                        reason='Saved protein graph unavailable; sequence dots are an inventory, not a similarity layout.')
    threshold=max(min_identity,display_identity)
    with open_graph(folder) as (db,source_info):
        select_graph(db, prepared)
        query = """ FROM main.edges e JOIN selected x ON x.n=e.a JOIN selected y ON y.n=e.b
                    JOIN proteins a ON a.n=e.a JOIN proteins b ON b.n=e.b
                    WHERE e.identity_percent>=? AND e.a!=e.b"""
        total = db.execute('SELECT COUNT(*)'+query, (min_identity,)).fetchone()[0]
        rows = db.execute('SELECT a.original,b.original,e.identity_percent,e.coverage_a,e.coverage_b'+query+
                          ' ORDER BY e.identity_percent DESC,e.a,e.b', (min_identity,))
        selector=BalancedEdges((r['protein_id'] for _,_,d,_ in prepared for r in d['proteins']),neighbors) if mode=='balanced' else None
        edges=[];eligible=0
        with (Path(full_csv).open('w',newline='') if full_csv is not None else nullcontext()) as stream:
            writer=csv.DictWriter(stream,SEQUENCE_EDGE_FIELDS) if stream is not None else None
            if writer:writer.writeheader()
            for a,b,identity,ca,cb in rows:
                if not all(math.isfinite(v) for v in [identity,ca,cb]) or not 0<=identity<=100 or not 0<=ca<=1 or not 0<=cb<=1:
                    raise ValueError('Invalid numeric sequence graph edge')
                edge=dict(source=a,target=b,identity_percent=identity,coverage_a=ca,coverage_b=cb)
                if writer:writer.writerow(edge)
                if identity<threshold:continue
                eligible+=1
                if selector:selector.add(edge)
                elif not maximum or len(edges)<maximum:edges.append(edge)
        if selector:edges,details=selector.finish(maximum)
        else:details=dict(eligible_edges=eligible,truncated=len(edges)<eligible,sparsified=False)
    return edges, dict(source_info,**details,available=True,total_edges=total,embedded_edges=len(edges),
                       display_mode=mode,max_edges=maximum,source_min_identity=min_identity,
                       selection=('Maximum-identity spanning forest plus strongest k edges per protein' if selector else 'All eligible retained pairs, or explicit strongest-edge limit'),
                       min_identity=threshold,full_csv=Path(full_csv).name if full_csv is not None else None,
                       metric='Pairwise amino-acid identity of the HSP retained by the original MCL graph; not ANI or genome-wide AAI')


def csv_text(rows, fields):
    import io
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fields, extrasaction='ignore')
    writer.writeheader(); writer.writerows(rows)
    return stream.getvalue()


def write_report(output, prepared, clustering=None, rules_path=None, min_identity=0, sequence_max_edges=0, *, predictions=None, prediction_source=None, family_decisions=None, structures=None, sequence_network='balanced', sequence_neighbors=5, sequence_min_identity=35):
    output = Path(output).resolve()
    supplied=predictions is not None
    if not supplied and not output.is_file():
        examples = sorted(p.name for p in output.parent.glob('*predictions*.csv'))[:5]
        raise ValueError(f'Existing prediction CSV not found: {output}. '
                         f'--report-only needs its actual filename; nearby prediction CSVs: {examples or "none"}')
    if not supplied:
        predictions = read_predictions(output)
        prediction_source = output
    annotation_method='saved_cluster_predictions' if prediction_source else 'not_inferred'
    rules, rule_source = rules_from(rules_path)
    nodes = [metrics(data, predictions[data['cluster']], rules) for _, _, data, _ in prepared if data['cluster'] in predictions]
    if not nodes:
        raise ValueError('No saved prediction rows match the input cluster CSVs')
    decisions=read_decisions(family_decisions,{n['cluster'] for n in nodes})
    apply_triage(nodes,decisions)
    structure_records,structure_statuses=attach_structures(nodes,prepared,structures)
    # Only include clusters actually written, including a partial API run.
    selected = [item for item in prepared if item[2]['cluster'] in predictions]
    edges, similarity = similarity_edges(clustering, selected, nodes, min_identity)
    proteins = sequence_nodes(selected, rules)
    for protein in proteins:
        protein['structure_matches']=structure_records.get(protein['protein_id'],[])[:20]
        protein['structure_lookup_status']=sorted(structure_statuses.get(protein['protein_id'],{'not_assessed'}))
    sequence_edges_path = output.with_name(output.stem+'_sequence_similarity.csv')
    protein_edges, protein_similarity = sequence_edges(clustering, selected, min_identity, sequence_max_edges,
        mode=sequence_network,neighbors=sequence_neighbors,display_identity=sequence_min_identity,full_csv=sequence_edges_path)
    if clustering is not None and fingerprint(clustering) != similarity['source_sha256']:
        raise ValueError('Protein graph changed between family and sequence exports; retry with a stable graph')
    node_csv, edge_csv = csv_text(nodes, NODE_FIELDS), csv_text(edges, EDGE_FIELDS)
    html_path = output.with_suffix('.html')
    node_path = output.with_name(output.stem+'_evidence.csv')
    edge_path = output.with_name(output.stem+'_similarity.csv')
    sequence_path = output.with_name(output.stem+'_sequences.html')
    sequence_csv_path = output.with_name(output.stem+'_sequence_evidence.csv')
    sequence_edges_path = output.with_name(output.stem+'_sequence_similarity.csv')
    triage_path=output.with_name(output.stem+'_triage.csv')
    focus_path=output.with_name(output.stem+'_focus_membership.tsv')
    template_decisions=output.with_name(output.stem+'_decisions_template.csv')
    if family_decisions is not None and Path(family_decisions).resolve() in {triage_path,focus_path,template_decisions}:
        raise ValueError('Use a separate reviewer-decision CSV, not a generated triage/template output')
    manifest_path = output.with_name(output.stem+'_report_manifest.json')
    payload = dict(default_view='all',triage_counts=dict(Counter(n['screening_decision'] for n in nodes)),annotation_method=annotation_method,version=REPORT_VERSION, view='families', sequence_report=sequence_path.name, nodes=nodes, edges=edges, similarity=similarity,
                   rules=rules, node_csv=node_csv, edge_csv=edge_csv,
                   summary='Protein-family evidence overview',
                   limitations=['Heme-protein is a canonical CXXCH motif screen. Counts estimate motif sites, not measured hemes.',
                                'Surface-domain Yes/No refers to the configured binding-domain registry, not measured localization. G5 and sortase are separate.',
                                'Protein CSVs do not provide genomic neighborhoods, secretion predictions, structures, query taxonomy or organism-level EET capability.',
                                'Functional colors and deprioritization are reproducible triage rules, not experimentally validated EET classifications. No source proteins are removed.'])
    template_path = Path(__file__).with_name('cluster_evidence_viewer.html')
    script_path = Path(__file__).with_name('cluster_evidence_viewer.js')
    def render(path, content):
        from report_presentation import viewer_template
        encoded = json.dumps(content, ensure_ascii=False, allow_nan=False).replace('&', '\\u0026').replace('<', '\\u003c').replace('>', '\\u003e').replace('\u2028', '\\u2028').replace('\u2029', '\\u2029')
        path.write_text(viewer_template('evidence').replace('@@DATA@@', encoded))
    render(html_path, payload)
    node_path.write_text(node_csv); edge_path.write_text(edge_csv)
    protein_csv = csv_text([dict(row,domains=' | '.join(row['domains']),
                                predicted_gene=predictions[row['cluster']]['predicted_gene'],
                                predicted_product=predictions[row['cluster']]['predicted_product']) for row in proteins], SEQUENCE_FIELDS)
    sequence_payload = dict(default_view='all',triage_counts=payload['triage_counts'],annotation_method=annotation_method,version=REPORT_VERSION,view='sequences',nodes=proteins,clusters=nodes,edges=protein_edges,
                            family_report=html_path.name,similarity=protein_similarity,rules=rules,
                            limitations=payload['limitations'],node_csv=','.join(SEQUENCE_FIELDS)+'\n',edge_csv=','.join(SEQUENCE_EDGE_FIELDS)+'\n')
    render(sequence_path, sequence_payload)
    sequence_csv_path.write_text(protein_csv)
    triage_path.write_text(csv_text(nodes,TRIAGE_FIELDS))
    template_decisions.write_text(csv_text([dict(cluster=n['cluster'],decision='',reason='') for n in nodes],['cluster','decision','reason']))
    with focus_path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,['protein_id','cluster','screening_decision'],delimiter='\t');writer.writeheader()
        focused={n['cluster']:n['screening_decision'] for n in nodes if n['focus']}
        writer.writerows(dict(protein_id=p['protein_id'],cluster=p['cluster'],screening_decision=focused[p['cluster']]) for p in proteins if p['cluster'] in focused)
    manifest = dict(tool='cluster_evidence_report', schema=REPORT_VERSION,
                    created_utc=datetime.now(timezone.utc).isoformat(), rules=rule_source, triage_counts=payload['triage_counts'],
                    family_decisions_sha256=digest(Path(family_decisions)) if family_decisions else None,
                    structures_sha256=digest(Path(structures)) if structures else None,
                    rules_used=rules, similarity=similarity,
                    input_sha256={str(p):h for p,h,_,_ in selected}, annotation_method=annotation_method,
                    prediction_source=str(prediction_source) if prediction_source else None,
                    predictions_sha256=digest(Path(prediction_source)) if prediction_source else None,
                    script_sha256=digest(Path(__file__)), graph_reader_sha256=digest(Path(__file__).with_name('saved_similarity_graph.py')), viewer_sha256=digest(script_path), template_sha256=digest(template_path), sparsifier_sha256=digest(Path(__file__).with_name('sparse_network.py')),
                    clusters=len(nodes), edges=len(edges), sequences=len(proteins), sequence_similarity=protein_similarity, api_requests=0,
                    output_sha256={str(p):digest(p) for p in [html_path, node_path, edge_path, sequence_path, sequence_csv_path, sequence_edges_path,triage_path,focus_path,template_decisions]})
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')
    return html_path
