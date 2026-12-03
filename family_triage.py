"""Auditable family screening decisions; never changes gene/product inference."""
import csv
from pathlib import Path

DECISIONS = {
 'eet_candidate': ('Candidate EET-related family', True, '#7b3294'),
 'unknown': ('Unknown / function unresolved', True, '#68737d'),
 'mixed_review': ('Mixed / conflicting evidence', True, '#cc8e27'),
 'other_function_review': ('ABC transport function — separate evidence', False, '#477c9c'),
 'alternative_redox': ('Other respiratory redox function', False, '#008c95'),
 'unrelated_supported': ('Supported alternative primary function', False, '#c4cbd0'),
 'retained_manual': ('Retained by reviewer', True, '#477b41'),
 'excluded_manual': ('Marked non-candidate by reviewer', False, '#c4cbd0'),
}
MANUAL = {'retain': 'retained_manual', 'exclude': 'excluded_manual', 'review': 'mixed_review'}
FIELDS=['cluster','screening_decision','focus','decision_source','decision_reason','n_proteins',
        'annotation_group','predicted_gene','predicted_product','heme_proteins','surface_proteins',
        'heme_surface_same_protein','cytochrome_domain_proteins','uninformative_nr_proteins']


def read_decisions(path, clusters):
    if path is None:return {}
    result={}
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:
        reader=csv.DictReader(stream)
        if not {'cluster','decision','reason'}<=set(reader.fieldnames or []):
            raise ValueError('Family decision CSV needs cluster,decision,reason columns')
        seen=set()
        for row in reader:
            cluster=row.get('cluster')
            if None in row or not cluster or cluster in seen or cluster not in clusters:
                raise ValueError(f'Unknown, repeated or malformed family decision: {cluster!r}')
            seen.add(cluster)
            decision=(row.get('decision') or '').strip().lower();reason=(row.get('reason') or '').strip()
            if not decision:
                if reason:raise ValueError(f'{cluster}: a reason requires retain, exclude or review')
                continue
            if decision not in MANUAL or not reason:
                raise ValueError(f'{cluster}: use retain/exclude/review and a nonempty reason')
            result[cluster]=(MANUAL[decision],reason)
    return result


def apply(nodes, overrides):
    for node in nodes:
        status=node['candidate_status']
        if status=='deprioritized_alternative':decision='unrelated_supported'
        elif status in {'prioritize_surface_heme','review_eet_annotation'}:decision='eet_candidate'
        elif status=='review_alternative_redox':decision='alternative_redox'
        elif node.get('separate_function_review'):decision='other_function_review'
        elif node['group']=='mixed' or (status=='review_function' and node['group']!='cytochrome'):decision='mixed_review'
        else:decision='unknown'  # Generic cytochrome / DUF is not a resolved EET function.
        reason=node['status_reason']
        source='configured_evidence_rules'
        if node['cluster'] in overrides:
            decision,reason=overrides[node['cluster']];source='reviewer_override'
        label,focus,color=DECISIONS[decision]
        if decision=='unrelated_supported':label='Supported function: '+node['annotation_group']
        node.update(screening_decision=decision,screening_label=label,focus=focus,
                    decision_source=source,decision_reason=reason,screening_color=color)
    return nodes
