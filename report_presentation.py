"""Shared, offline typography and scientific summaries for the HTML reports."""
import base64
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).parent


@lru_cache(maxsize=1)
def presentation_css():
    faces = []
    for weight, name in [(400, 'Regular'), (700, 'Bold')]:
        content = base64.b64encode((ROOT / 'assets/fonts' / f'BarlowCondensed-{name}.woff2').read_bytes()).decode()
        faces.append(f"@font-face{{font-family:MABCondensed;src:url(data:font/woff2;base64,{content}) format('woff2');font-weight:{weight};font-style:normal;font-display:swap}}")
    license = (ROOT / 'assets/fonts/OFL.txt').read_text(encoding='utf-8').replace('*/', '* /')
    return '/* Barlow Condensed font license:\n' + license + '\n*/\n' + '\n'.join(faces) + '\n' + (ROOT / 'report_presentation.css').read_text(encoding='utf-8')


def presentation_script():
    return (ROOT / 'report_presentation.js').read_text(encoding='utf-8')


def style_document(text):
    if 'id="academic-style"' in text:
        return text
    style = '<style id="academic-style">' + presentation_css() + '</style>'
    script = '<script id="academic-presentation">' + presentation_script() + '</script>'
    if '</head>' in text:
        return text.replace('</head>', style + script + '</head>', 1)
    return style + script + text


def viewer_template(kind):
    names = {'evidence': 'cluster_evidence_viewer', 'network': 'network_viewer', 'atlas': 'atlas_template'}
    name = names[kind]
    template = (ROOT / (name + '.html')).read_text(encoding='utf-8').replace('system-ui', 'MABCondensed')
    if kind == 'atlas':
        template = template.replace('__FEATURE_SCRIPT__', (ROOT / 'atlas_features.js').read_text(encoding='utf-8'))
    else:
        template = template.replace('@@SCRIPT@@', (ROOT / (name + '.js')).read_text(encoding='utf-8').replace('system-ui', 'MABCondensed'))
    return style_document(template)


def scientific_overview(data):
    """Use recorded observations, with coverage limits, rather than novelty calls."""
    s, rows = data['summary'], data['proteins']
    families = Counter(r['sequence_cluster'] for r in rows)
    singles = sum(n == 1 for n in families.values())
    largest = max(families.values(), default=0)
    n = s['proteins']
    family_text = (f"The dataset comprises {n:,} proteins assigned to {s['sequence_families']:,} sequence families. "
                   f"{singles:,} families contain a single protein; the largest contains {largest:,} proteins.")
    result = dict(sequence=family_text, singleton_families=singles, largest_family=largest)
    if s.get('structure_analysis_complete'):
        available = s['proteins_with_coordinates']
        pct = 100 * available / n if n else 0
        result['structure'] = (f"Coordinates represent {available:,} proteins ({pct:.1f}% of the dataset), using "
                               f"{s['unique_coordinate_models']:,} distinct coordinate models. "
                               f"Structural comparisons delineate {s['structure_clusters']:,} groups within the represented subset.")
        lookup = sum(not r.get('model_id') and r.get('retrieval_status') == 'lookup_error_or_limit' for r in rows)
        missing = s['proteins_without_coordinates']
        result['coverage_note'] = (f"{missing:,} proteins remain without coordinates. " +
            (f"Unresolved lookups or search limits account for {lookup:,} of these cases; this does not establish structural novelty."
             if lookup else "Missing coordinates alone do not establish structural novelty."))
        structure_to_sequence, sequence_to_structure = defaultdict(set), defaultdict(set)
        for row in rows:
            if row.get('structure_cluster'):
                structure_to_sequence[row['structure_cluster']].add(row['sequence_cluster'])
                sequence_to_structure[row['sequence_cluster']].add(row['structure_cluster'])
        cross = sum(len(v) > 1 for v in structure_to_sequence.values())
        split = sum(len(v) > 1 for v in sequence_to_structure.values())
        result.update(cross_family_structural_groups=cross, sequence_families_with_multiple_structural_groups=split)
        result['relationships'] = (f"{cross:,} structural groups contain proteins from more than one sequence family, "
            f"and {split:,} sequence families are represented in more than one structural group. "
            "These overlaps can help identify conserved folds or differences in domain architecture. "
            "Partial structures and reuse of homologous templates can also influence this correspondence.")
    else:
        result.update(structure='Structural comparisons are incomplete for this dataset.',
                      coverage_note='Interpret structural diversity within the subset assessed so far.',
                      relationships='Sequence and structure correspondence will be summarized when structural assignments are available.')
    atlas = data.get('documents', {}).get(data.get('tabs', {}).get('structures'), {}).get('data', {})
    feature_info = atlas.get('metadata', {}).get('features', {})
    count = feature_info.get('proteins_with_domain_positions')
    prefix = f"Domain calls with residue positions occur in {count:,} proteins. " if count is not None else ''
    result['domains'] = prefix + ("Domain co-occurrence summarizes recurring combinations within proteins. "
        "Heme-related motifs localize putative binding sites; domain associations and motifs alone do not establish heme occupancy or electron-transfer activity.")
    return result


def render_consolidated(data):
    from report_methods import family_analysis_csv, methods_html
    data['overview'] = scientific_overview(data)
    data.setdefault('exports', {})['family_analysis'] = family_analysis_csv(data)
    data['presentation'] = dict(css=presentation_css(), script=presentation_script())
    import json
    encoded = json.dumps(data, ensure_ascii=False, separators=(',', ':'), allow_nan=False)
    encoded = encoded.replace('<', '\\u003c').replace('&', '\\u0026').replace('\u2028', '\\u2028').replace('\u2029', '\\u2029')
    template = (ROOT / 'pipeline_viewer.html').read_text(encoding='utf-8')
    return (template.replace('__REPORT_CSS__', presentation_css())
            .replace('__METHODS_HTML__', methods_html(data)).replace('__PIPELINE_JSON__', encoded))


def restyle_report(source, destination):
    """Update an already self-contained report; scientific payloads are retained."""
    from consolidated_report import payload
    source, destination = Path(source), Path(destination)
    data = payload(source.read_text(encoding='utf-8'), 'pipeline-data')
    if data is None or not {'summary', 'proteins', 'documents', 'tabs', 'run'}.issubset(data):
        raise ValueError('Expected a consolidated protein report with pipeline-data')
    data['templates'] = {kind: viewer_template(kind) for kind in ['evidence', 'network', 'atlas']}
    import structure_followup as io
    io.atomic_text(destination, render_consolidated(data))
    return destination
