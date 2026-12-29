#!/usr/bin/env python3
"""Export a conservative EET candidate set using existing per-protein annotations.

Exclusions concern the direct EET marker screen, not every possible contribution
to EET physiology. No searches, predictions or family-label inference are run.
"""
import argparse
from collections import Counter
import csv
from html.parser import HTMLParser
import io
import json
from pathlib import Path
import re
import sys

from Bio import SeqIO
from cluster_annotation_votes import surface_matches
from common import open_fasta, sha256
from structure_followup import atomic_text, write_json

VERSION = 1
RULES = [
    ('dnaj_chaperone',
     r'\b(?:DnaJ|Hsp40|chaperone|chaperonin)\b',
     r'\b(?:DnaJ(?:_C)?|PF00226|PF01556)\b',
     'Concordant NR chaperone annotation and DnaJ/J-domain evidence'),
    ('uvra_dna_repair',
     r'\bUvrA\b|\bUvrABC\s+(?:system\s+)?(?:protein|subunit)\s+A\b|'
     r'\bexcinuclease\s+ABC[, ]+(?:subunit\s+(?:Uvr)?A|A\s+subunit)\b',
     r'\b(?:UvrA(?:_DNA[-_]bind|_inter)?|PF17755|PF17760)\b',
     'Concordant NR UvrA annotation and UvrA-specific domain evidence'),
]
EET = re.compile(
    r'cytochrom|multiha?em|extracellular\s+electron\s+transfer|'
    r'\b(?:Mtr[ACF]|Omc[ASEZ]|PplA|NrfA)\b', re.I)
ZINC = re.compile(r'zinc[ -]?(?:finger|ribbon)|\bzf[-_]|\bDZR\b', re.I)
FIELDS = ['protein_id', 'sequence_cluster', 'decision', 'rule', 'reason',
          'top_nr_product', 'domains', 'heme_motif_count']


class Blocks(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.active = None
        self.blocks = {}

    def handle_starttag(self, tag, attrs):
        if tag == 'script':
            key = dict(attrs).get('id')
            self.active = key if key in {'report-data', 'pipeline-data', 'structure-report-data'} else None
            if self.active:
                if self.active in self.blocks:
                    raise ValueError('Repeated annotation data block')
                self.blocks[self.active] = []

    def handle_endtag(self, tag):
        if tag == 'script':
            self.active = None

    def handle_data(self, text):
        if self.active:
            self.blocks[self.active].append(text)


def read_annotations(path):
    text = Path(path).read_text(encoding='utf-8-sig')
    if Path(path).suffix.lower() == '.json':
        data = json.loads(text)
    else:
        parser = Blocks()
        parser.feed(text)
        key = next((k for k in ['pipeline-data', 'structure-report-data', 'report-data'] if k in parser.blocks), None)
        if key is None:
            raise ValueError('Expected a sequence, structure-preparation or consolidated report HTML, or annotation JSON')
        data = json.loads(''.join(parser.blocks[key]))
    if 'annotations' in data:
        data = data['annotations']
    nodes = data.get('proteins', data.get('nodes'))
    if not isinstance(nodes, list) or not nodes:
        raise ValueError('No per-protein annotations; supply the sequence report rather than a family-only report')
    rows = {}
    for node in nodes:
        pid = node.get('protein_id')
        if not isinstance(pid, str) or not pid or any(c.isspace() for c in pid) or pid in rows:
            raise ValueError('Missing, malformed or duplicate protein ID in annotations')
        rows[pid] = node
    return rows


def decide(pid, node, *, dnaj_only=False):
    if node is None:
        return dict(protein_id=pid, sequence_cluster='', decision='retain_review', rule='missing_annotation',
                    reason='ID absent from supplied annotations', top_nr_product='', domains='', heme_motif_count='')
    domains = node.get('domains') or []
    if isinstance(domains, list):
        domains = '; '.join(str(d) for d in domains)
    elif not isinstance(domains, str):
        raise ValueError(f'{pid}: malformed domain annotations')
    product = str(node.get('top_nr_product') or '')
    row = dict(protein_id=pid, sequence_cluster=node.get('sequence_cluster', node.get('cluster', '')),
               top_nr_product=product, domains=domains, heme_motif_count=node.get('heme_motif_count', ''))
    # Protect contradictory/EET evidence before considering any exclusion rule.
    if EET.search(product + ' ' + domains):
        return dict(row, decision='retain_eet_evidence', rule='eet_or_cytochrome',
                    reason='EET/cytochrome annotation or domain requires retention and review')
    try:
        motif = float(row['heme_motif_count'] or 0) > 0
    except (TypeError, ValueError):
        motif = False
    binding = any(value['category'] == 'binding' for value in surface_matches(domains.replace(';', '|')).values())
    binding |= str(node.get('surface_domain', '')).lower() in {'yes', 'true'}
    if motif and binding:
        return dict(row, decision='retain_eet_evidence', rule='heme_and_surface',
                    reason='Heme motif and registered surface-binding evidence on the same protein')
    partial = []
    for rule, product_pattern, domain_pattern, reason in RULES:
        if dnaj_only and rule != 'dnaj_chaperone':
            continue
        product_hit = bool(re.search(product_pattern, product, re.I))
        domain_hit = bool(re.search(domain_pattern, domains, re.I))
        if product_hit and domain_hit:
            return dict(row, decision='exclude_alternative_function', rule=rule, reason=reason)
        if product_hit or domain_hit:
            partial.append(rule)
    if ZINC.search(product + ' ' + domains):
        return dict(row, decision='retain_review', rule='zinc_domain_only',
                    reason='Zinc-binding annotation alone does not establish an alternative primary function')
    if partial:
        return dict(row, decision='retain_review', rule='incomplete_evidence',
                    reason='Product and diagnostic domain do not agree: ' + ', '.join(partial))
    return dict(row, decision='retain', rule='no_exclusion', reason='No supported exclusion rule matched')


def run_filter(annotations, output, fasta=None, *, dnaj_only=False):
    annotations, output = Path(annotations).resolve(), Path(output).resolve()
    fasta = Path(fasta).resolve() if fasta else None
    for source in [annotations, fasta]:
        if source and (output == source or output in source.parents):
            raise ValueError('Filter output must not contain the input FASTA or annotations')
    config = dict(annotations_sha256=sha256(annotations),
                  input_sha256=sha256(fasta) if fasta else None, rules_version=VERSION)
    if dnaj_only:
        config['dnaj_only'] = True
    if output.exists() and any(output.iterdir()):
        saved = output / 'filter_summary.json'
        if not saved.is_file() or json.loads(saved.read_text()).get('inputs') != config:
            raise ValueError('Choose an empty filter output directory; input annotations or sequences changed')
    nodes = read_annotations(annotations)
    records = None
    if fasta:
        with open_fasta(fasta) as handle:
            records = list(SeqIO.parse(handle, 'fasta'))
        ids = [r.id for r in records]
        if not ids or len(ids) != len(set(ids)):
            raise ValueError('Input FASTA is empty or has duplicate IDs')
        # Reused IDs from another input are unsafe when a sequence hash is available.
        import hashlib
        for record in records:
            expected = nodes.get(record.id, {}).get('sequence_sha256')
            actual = hashlib.sha256(str(record.seq).upper().rstrip('*').encode()).hexdigest()
            if expected and expected != actual:
                raise ValueError(f'{record.id}: sequence differs from supplied annotations')
    else:
        ids = list(nodes)
    rows = [decide(pid, nodes.get(pid), dnaj_only=dnaj_only) for pid in ids]
    excluded = {r['protein_id'] for r in rows if r['decision'] == 'exclude_alternative_function'}
    kept = [pid for pid in ids if pid not in excluded]
    summary = dict(workflow='eet_candidate_filter', inputs=config, input_proteins=len(ids),
                   retained_proteins=len(kept), excluded_proteins=len(excluded),
                   decisions=dict(Counter(r['decision'] for r in rows)),
                   exclusion_rules=dict(Counter(r['rule'] for r in rows if r['protein_id'] in excluded)),
                   annotation_ids_not_in_input=len(set(nodes) - set(ids)),
                   excluded_ids=[pid for pid in ids if pid in excluded],
                   scope='Direct EET marker screen; generic zinc-binding and unresolved proteins retained')
    text = io.StringIO(newline='')
    writer = csv.DictWriter(text, FIELDS, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    output.mkdir(parents=True, exist_ok=True)
    atomic_text(output / 'filter_decisions.tsv', text.getvalue())
    atomic_text(output / 'retained_ids.txt', ''.join(pid + '\n' for pid in kept))
    atomic_text(output / 'excluded_ids.txt', ''.join(pid + '\n' for pid in ids if pid in excluded))
    if records is not None:
        for name, members in [('retained.faa', (r for r in records if r.id not in excluded)),
                              ('excluded.faa', (r for r in records if r.id in excluded))]:
            text = io.StringIO()
            SeqIO.write(members, text, 'fasta')
            atomic_text(output / name, text.getvalue())
    write_json(output / 'filter_summary.json', summary)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-a', '--annotations', type=Path, required=True,
                        help='Existing per-protein sequence/consolidated report HTML or annotation JSON')
    parser.add_argument('-i', '--input', type=Path, help='Original protein FASTA; include to export retained/excluded FASTAs')
    parser.add_argument('-o', '--output', type=Path, required=True)
    parser.add_argument('--dnaj-only', action='store_true',
                        help='Exclude only supported DnaJ chaperones; retain UvrA and all other functions')
    args = parser.parse_args(argv)
    try:
        summary = run_filter(args.annotations, args.output, args.input, dnaj_only=args.dnaj_only)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f'Error: {exc}', file=sys.stderr)
        return 2
    print(f"Retained {summary['retained_proteins']:,}; excluded {summary['excluded_proteins']:,}; "
          f"audit: {args.output / 'filter_decisions.tsv'}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
