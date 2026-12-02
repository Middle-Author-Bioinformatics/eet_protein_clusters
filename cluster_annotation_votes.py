"""Observed-label votes and same-protein heme/surface evidence; no API calls."""
from collections import Counter, defaultdict
import re

GENE_COLUMNS = ['top_nr_gene', 'assigned_gene', 'gene_name', 'gene']
MISSING = {'', 'unknown', 'unavailable', 'n/a', 'na', 'none', '-', 'no qualifying nr hit',
           'nr hit; description unavailable'}
# Pfam/InterPro entry metadata checked 2026-12-02. Associations are model evidence,
# not localization measurements. G5 and sortase are deliberately separate classes.
SURFACE_MODELS = {
    'PF00395': ('SLH', 'binding', ['slh', 's-layer homology domain']),
    'PF01473': ('Choline_bind_1', 'binding', ['choline_bind_1', 'cw_binding_1', 'putative cell wall binding repeat']),
    'PF04122': ('CW_binding_2', 'binding', ['cw_binding_2', 'cwb2', 'cell wall binding domain 2 (cwb2)']),
    'PF01476': ('LysM', 'binding', ['lysm', 'lysm domain', 'lysm_2']),
    'PF07501': ('G5', 'context', ['g5', 'g5 domain', 'g5_2']),
    'PF04203': ('Sortase', 'machinery', ['sortase', 'sortase domain']),
}


def clean(value):
    return ' '.join(str(value or '').split())


def assigned_gene(row):
    """Count supplied gene symbols or explicit gene= tags, never inferred symbols."""
    values = [clean(row.get(field)) for field in GENE_COLUMNS]
    values = [v for v in values if v.casefold() not in MISSING]
    if not values:
        values = re.findall(r'\bgene(?:_name)?\s*=\s*([A-Za-z][A-Za-z0-9_.-]*)',
                            row.get('top_nr_product', ''), flags=re.I)
    if len({v.casefold() for v in values}) > 1:
        raise ValueError(f"{row['protein_id']}: conflicting assigned gene symbols")
    value = values[0] if values else ''
    if value and not re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]*', value):
        raise ValueError(f"{row['protein_id']}: assigned gene must be one symbol")
    return value


def vote(values, fallback):
    groups = defaultdict(Counter)
    for value in values:
        label = clean(value)
        if label.casefold() not in MISSING:
            groups[label.casefold()][label] += 1
    counts = {key: sum(spellings.values()) for key, spellings in groups.items()}
    if not counts:
        return dict(label=fallback, count=0, assigned=0, ties=[], labels=[])
    maximum = max(counts.values())
    leaders = sorted(key for key, count in counts.items() if count == maximum)
    display = {key: sorted(spellings, key=lambda s: (-spellings[s], s))[0]
               for key, spellings in groups.items()}
    return dict(label=display[leaders[0]], count=maximum, assigned=sum(counts.values()),
                ties=[display[key] for key in leaders] if len(leaders) > 1 else [],
                labels=[dict(label=display[key], proteins=counts[key])
                        for key in sorted(counts, key=lambda k: (-counts[k], k))])


def surface_matches(value):
    result = {}
    for part in value.split('|'):
        accessions = ['PF'+digits for digits in re.findall(r'\b(?:pfam|PF)(\d{5})(?:\.\d+)?\b', part, re.I)]
        name = re.sub(r'\s*\[[^\]]*\]\s*$', '', part).strip().casefold()
        # Names are a fallback for CDD signatures such as LysM [cd00118].
        for accession, (label, category, aliases) in SURFACE_MODELS.items():
            if accession in accessions or name in aliases:
                result[part.strip()] = dict(name=label, category=category, reference_family=accession,
                                            reported_domain=part.strip())
    return result


def registry_hints(rows):
    """Known same-protein combinations, not an exhaustive surface-domain classifier."""
    hits = {category: [] for category in ['binding', 'context', 'machinery']}
    for row in rows:
        if row.get('heme_motif_count', 0) <= 0:
            continue
        found = surface_matches(row['domains'])
        for category in hits:
            domains = [value['reported_domain'] for value in found.values() if value['category'] == category]
            if domains:
                hits[category].append(dict(protein_id=row['protein_id'], domains=sorted(domains)))
    return hits


def frequencies(values):
    """Provide observed label counts only: no selected label or tie decision."""
    counts = Counter(clean(value) for value in values if clean(value).casefold() not in MISSING)
    return [dict(label=label, proteins=count) for label, count in
            sorted(counts.items(), key=lambda item: (-item[1], item[0].casefold(), item[0]))]


def reasoning_context(rows):
    products = frequencies(row['top_nr_product'] for row in rows)
    genes = frequencies(assigned_gene(row) for row in rows)
    domains = Counter(domain for row in rows for domain in
                      {clean(part) for part in row['domains'].split('|') if clean(part)})
    return dict(product_counts=products, assigned_gene_counts=genes,
                proteins_with_assigned_product=sum(item['proteins'] for item in products),
                proteins_with_assigned_gene=sum(item['proteins'] for item in genes),
                domain_protein_counts=dict(sorted(domains.items())),
                same_protein_surface_hints=registry_hints(rows),
                surface_hints_scope='Known registry matches only; examine all supplied domain annotations too')


def summarize(rows):
    """Deterministic utility used exclusively by explicit --local-only execution."""
    products = vote((r['top_nr_product'] for r in rows), 'Uncharacterized protein family')
    genes = vote((assigned_gene(r) for r in rows), 'unknown')
    hits = registry_hints(rows)
    available = all('heme_motif_count' in row for row in rows)
    notes = [f"product_vote={products['count']}/{len(rows)}",
             f"gene_vote={genes['count']}/{len(rows)}"]
    if products['ties']:
        notes.append(f"product_tie={len(products['ties'])}")
    if genes['ties']:
        notes.append(f"gene_tie={len(genes['ties'])}")
    if not available:
        notes.append('heme_motifs=unavailable')
    for category, label in [('binding', 'heme+surface'), ('context', 'heme+G5_context'), ('machinery', 'heme+sortase')]:
        if hits[category]:
            domains = sorted({d for hit in hits[category] for d in hit['domains']})
            notes.append(f"{label}={len(hits[category])}/{len(rows)} ({', '.join(domains)})")
    return dict(rule='Most frequent assigned labels; whitespace/case normalized; alphabetic tie break. No gene inference.',
                product_vote=products, gene_vote=genes, same_protein_evidence=hits,
                annotation=dict(predicted_gene=genes['label'], predicted_product=products['label'], notes='; '.join(notes)))
