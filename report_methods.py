"""Paper-style methods and a portable family-analysis CSV from recorded results."""
from collections import Counter
import csv
from html import escape
import io
import math
import re


REFERENCES = {
    'diamond': ('Buchfink B, Reuter K, Drost HG (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND.', '10.1038/s41592-021-01101-x'),
    'mcl': ('Enright AJ, Van Dongen S, Ouzounis CA (2002). An efficient algorithm for large-scale detection of protein families.', '10.1093/nar/30.7.1575'),
    'pfam': ('Mistry J et al. (2021). Pfam: The protein families database in 2021.', '10.1093/nar/gkaa913'),
    'mafft': ('Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability.', '10.1093/molbev/mst010'),
    'fasttree': ('Price MN, Dehal PS, Arkin AP (2010). FastTree 2: approximately maximum-likelihood trees for large alignments.', '10.1371/journal.pone.0009490'),
    'afdb': ('Varadi M et al. (2024). AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences.', '10.1093/nar/gkad1011'),
    'foldseek': ('van Kempen M et al. (2024). Fast and accurate protein structure search with Foldseek.', '10.1038/s41587-023-01773-0'),
    'tmalign': ('Zhang Y, Skolnick J (2005). TM-align: a protein structure alignment algorithm based on the TM-score.', '10.1093/nar/gki524'),
    'umap': ('McInnes L, Healy J, Melville J (2018). UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction.', 'https://arxiv.org/abs/1802.03426'),
    'esmfold': ('Lin Z et al. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model.', '10.1126/science.ade2574'),
}


def family_analysis_csv(data):
    """Keep saved family-analysis columns and add recorded functional labels."""
    counts = Counter(row['sequence_cluster'] for row in data['proteins'])
    summaries = {row['cluster']: dict(row) for row in data.get('family_summary', [])}
    family_doc = data.get('documents', {}).get(data.get('tabs', {}).get('families'), {}).get('data', {})
    evidence = {row['cluster']: row for row in family_doc.get('nodes', [])}
    labels = ['predicted_gene', 'predicted_product', 'annotation_group', 'screening_label',
              'surface_domain', 'heme_protein', 'heme_motifs_median', 'prevalent_domains']
    rows = []
    for cluster in sorted(counts):
        row = summaries.get(cluster, {'cluster': cluster, 'proteins': counts[cluster]})
        if row.get('proteins') in (None, ''):
            row['proteins'] = counts[cluster]
        for key in labels:
            if key in evidence.get(cluster, {}):
                row[key] = evidence[cluster][key]
        rows.append(row)
    fields = ['cluster', 'proteins'] + list(dict.fromkeys(key for row in rows for key in row
                                                       if key not in ('cluster', 'proteins')))
    out = io.StringIO(newline='')
    writer = csv.DictWriter(out, fields, lineterminator='\r\n')
    writer.writeheader()
    writer.writerows(rows)
    return {'filename': 'family_analysis.csv', 'rows': len(rows), 'csv': out.getvalue()}


def _number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def _fmt(value, scale=1):
    number = _number(value)
    return escape(f'{number * scale:g}') if number is not None else None


def methods_html(data):
    """Describe the completed analysis; missing imported settings stay missing."""
    summary = data['summary']
    params = data.get('run', {}).get('parameters') or {}
    docs = data.get('documents', {})
    tabs = data.get('tabs', {})
    family = docs.get(tabs.get('families'), {}).get('data', {})
    search = family.get('similarity', {}).get('original_search_parameters', {})
    software = family.get('similarity', {}).get('software', {})
    atlas = docs.get(tabs.get('structures'), {}).get('data', {})
    meta = atlas.get('metadata', {})
    cluster = meta.get('cluster_settings', {})
    used = []

    def cite(*keys):
        result = []
        for key in keys:
            if key not in used:
                used.append(key)
            n = used.index(key) + 1
            result.append(f'<a href="#method-ref-{n}">[{n}]</a>')
        return '<sup class="cite">' + ','.join(result) + '</sup>'

    def version(name):
        raw = str(software.get(name) or '').splitlines()[0:1]
        if not raw:
            return ''
        cleaned = re.sub(r'^(?:diamond version|mcl|foldseek)\s*', '', raw[0], flags=re.I)
        return ' (v' + escape(cleaned) + ')'

    parts = ['<article class="paper-methods" id="methodsText"><h2>Methods</h2>',
             '<h3>Protein sequences and sequence clustering</h3>']
    identity = _fmt(params.get('min_identity', search.get('min_identity')))
    coverage = _fmt(params.get('min_coverage', search.get('min_coverage')), 100)
    inflation = _fmt(params.get('inflation', search.get('inflation')))
    selection = data.get('run', {}).get('candidate_filter')
    if selection:
        excluded = int(selection['excluded_proteins'])
        noun = 'protein' if excluded == 1 else 'proteins'
        verb = 'was' if excluded == 1 else 'were'
        functions = ('DnaJ chaperone' if selection.get('inputs', {}).get('dnaj_only')
                     else 'DnaJ chaperone or UvrA DNA-repair')
        parts.append('<p>' +
                     f"The input contained {int(selection['input_proteins']):,} proteins. "
                     f"Before clustering, {excluded:,} {noun} with concordant "
                     f'per-protein NR product and diagnostic domain evidence for {functions} function '
                     f'{verb} excluded from the direct EET candidate screen. Proteins with EET/cytochrome evidence or '
                     'same-protein heme-motif and surface-binding evidence were retained. Generic zinc-binding '
                     'annotations and unresolved cases were retained for review. Decisions were recorded for every '
                     'input protein; family consensus labels were not used for exclusion.</p>')
    text = (f"The {'retained' if selection else 'supplied'} dataset comprised {summary['proteins']:,} protein sequences. "
            f"Sequences were compared against one another using DIAMOND{version('diamond')}")
    sensitivity = search.get('sensitivity')
    text += ' in ' + escape(sensitivity) + ' mode.' if sensitivity else '.'
    text += ' ' + cite('diamond')
    criteria = []
    if identity is not None:
        criteria.append(f'at least {identity}% amino-acid identity')
    if coverage is not None:
        criteria.append(f'at least {coverage}% alignment coverage of each protein')
    if _number(search.get('evalue')) is not None:
        value = f"{float(search['evalue']):g}"
        if 'e' in value:
            mantissa, exponent = value.split('e')
            value = escape(mantissa) + ' × 10<sup>' + str(int(exponent)).replace('-', '−') + '</sup>'
        else:
            value = escape(value)
        criteria.append('an E-value of at most ' + value)
    if criteria:
        joined = criteria[0] if len(criteria) == 1 else ', '.join(criteria[:-1]) + ' and ' + criteria[-1]
        text += ' Alignments were retained with ' + joined + '.'
    else:
        text += ' Sequence comparison thresholds were not recorded in the supplied results.'
    weight = search.get('weight')
    if weight == 'neglog10-evalue':
        text += ' An undirected similarity graph was weighted by −log₁₀(E-value)'
        cap = _fmt(search.get('evalue_cap'))
        text += (f', capped at {cap}.' if cap is not None else '.')
    elif weight == 'bitscore':
        text += ' An undirected similarity graph was weighted by alignment bit score.'
    else:
        text += ' Retained similarities were represented as a weighted graph.'
    text += f" The graph was partitioned with Markov clustering (MCL){version('mcl')}"
    text += f', using an inflation parameter of {inflation}.' if inflation is not None else '.'
    text += ' Proteins without qualifying connections were retained as singletons. ' + cite('mcl')
    text += f" This produced {summary['sequence_families']:,} sequence families."
    parts.append('<p>' + text + '</p>')

    parts.append('<h3>Functional annotation and family sequence analyses</h3>')
    domain_text = ' '.join(str(row.get('domains', '')) for row in data['proteins'])
    domain_name = 'Pfam domains' if re.search(r'\bPF\d{5}', domain_text) else 'Saved domain calls'
    text = ('Putative protein functions and taxonomic annotations were associated with DIAMOND matches '
            'to the NCBI nonredundant protein database (NR). ' + domain_name +
            ' and heme-related sequence motifs, including CXXCH, were recorded for individual proteins.')
    if domain_name.startswith('Pfam'):
        text += ' ' + cite('pfam')
    text += (' Domain boundaries and motif positions refer to the original query sequence. '
             'For homologous templates, sequence alignment projects these features onto the corresponding '
             'coordinate residues; missing or ambiguously aligned positions are identified separately.')
    parts.append('<p>' + text + '</p>')
    text = ('Where sufficient sequence information was available, within-family sequences were aligned '
            'with MAFFT. Curated alignments supported family profile HMMs; the full alignments supported '
            'approximate maximum-likelihood protein trees inferred with FastTree. ' + cite('mafft', 'fasttree'))
    if summary.get('hmms_built') is not None and summary.get('trees_inferred') is not None:
        text += f" The recorded outputs contain {summary['hmms_built']:,} family HMMs and {summary['trees_inferred']:,} inferred trees."
    text += ' Family analysis measurements and annotation summaries are provided in the downloadable CSV.'
    parts.append('<p>' + text + '</p>')

    parts.append('<h3>Structure retrieval and coverage</h3>')
    identity = _fmt(params.get('structure_identity'))
    qcov = _fmt(params.get('structure_query_coverage', params.get('structure_coverage')))
    tcov = _fmt(params.get('structure_chain_coverage', params.get('structure_coverage')))
    text = ('NR hits were examined in ranked order and mapped through available accessions to Protein Data Bank '
            '(PDB) entries or AlphaFold Protein Structure Database models. ' + cite('afdb'))
    if identity is not None and qcov is not None and tcov is not None:
        text += (f' Candidates required at least {identity}% sequence identity, {qcov}% query coverage '
                 f'and {tcov}% target coverage. These criteria were checked again by aligning the observed '
                 'coordinate-chain sequence directly to the original query.')
    else:
        text += (' Downloaded coordinate chains were checked against the original query. '
                 'Retrieval identity or coverage settings absent from the supplied results are not inferred.')
    text += (' Exact full-length sequence matches were distinguished from homologous or incomplete templates. '
             'Repeated use of the same coordinate file and selected chain was represented by one structural model.')
    parts.append('<p>' + text + '</p>')
    if summary.get('structure_analysis_complete'):
        text = (f"Accepted coordinates represented {summary['proteins_with_coordinates']:,} of "
                f"{summary['proteins']:,} proteins: {summary['retrieved_exact']:,} exact sequence matches, "
                f"{summary['retrieved_homolog_or_partial']:,} homologous or partial templates")
        predicted = summary.get('esmfold_predictions', 0)
        text += f' and {predicted:,} ESMFold predictions.' if predicted else '. No de novo predictions are included.'
        if predicted:
            text += ' ' + cite('esmfold')
        missing = summary['proteins_without_coordinates']
        text += f' A further {missing:,} proteins remained without accepted coordinates.'
        incomplete = sum(not row.get('model_id') and row.get('retrieval_status') in
                         {'lookup_error_or_limit', 'lookup_error', 'candidate_limit', 'no_usable_mapping'}
                         for row in data['proteins'])
        if incomplete:
            text += f' Unresolved accession mappings, lookup failures or search limits affected {incomplete:,} of these proteins.'
        parts.append('<p>' + text + '</p>')
    else:
        parts.append('<p>Structural analysis was incomplete when these results were recorded.</p>')

    parts.append('<h3>Structural comparisons and visualization</h3>')
    score = _fmt(cluster.get('tm_score_threshold_query_normalized', params.get('tm_score')))
    cov = _fmt(cluster.get('bidirectional_coverage', params.get('structural_coverage')), 100)
    text = 'Selected coordinate chains were compared with Foldseek using TM-align. ' + cite('foldseek', 'tmalign')
    if score is not None and cov is not None:
        text += (f' Representative-based clustering used a query-normalized TM-score threshold of {score} '
                 f'and at least {cov}% alignment coverage of both coordinate chains. ')
    else:
        text += ' Structural grouping thresholds were not fully recorded in the supplied results. '
    if summary.get('structure_analysis_complete'):
        text += (f"The {summary['unique_coordinate_models']:,} distinct coordinate models were assigned to "
                 f"{summary['structure_clusters']:,} structural groups. ")
    text += 'These groups describe representative comparisons, rather than an all-pairs guarantee within each group.'
    parts.append('<p>' + text + '</p>')
    if meta.get('layout'):
        text = ('The atlas used a separate structural-neighbor graph, scored by the smaller of the query- and '
                'target-normalized TM-scores.')
        minimum = _fmt(meta.get('map_min_both_normalized_tm'))
        map_coverage = _fmt(meta.get('map_bidirectional_coverage'), 100)
        if minimum is not None and map_coverage is not None:
            text += f' Links required a score of at least {minimum} and at least {map_coverage}% coverage of each chain.'
        text += (' UMAP was applied within connected groups; smaller groups used direct layouts. '
                 'Disconnected groups were arranged separately. ' + cite('umap'))
        layout = meta['layout']
        neighbors, distance, seed = (_fmt(layout.get(k)) for k in ('neighbors', 'min_dist', 'seed'))
        if all(v is not None for v in (neighbors, distance, seed)):
            text += f' UMAP used {neighbors} neighbors, a minimum distance of {distance} and random seed {seed}.'
        text += (' Local neighborhoods can indicate fold similarity, while distances and orientations between '
                 'disconnected islands have no calibrated biological meaning.')
        parts.append('<p>' + text + '</p>')
    parts.append('<p class="limitation">Sequence similarity, shared folds and heme-related motifs support '
                 'functional hypotheses rather than demonstrating electron-transfer activity or heme occupancy. '
                 'Homologous templates are not predictions of differing query sequences, and an unresolved '
                 'database lookup does not establish structural novelty.</p>')
    parts.append('<h3>References</h3><ol class="references">')
    for n, key in enumerate(used, 1):
        label, target = REFERENCES[key]
        url = target if target.startswith('https://') else 'https://doi.org/' + target
        parts.append(f'<li id="method-ref-{n}">{escape(label)} '
                     f'<a href="{escape(url, quote=True)}" target="_blank" rel="noopener">'
                     + ('arXiv' if target.startswith('https://') else 'doi:' + escape(target)) + '</a></li>')
    parts.append('</ol></article>')
    return '\n'.join(parts)
