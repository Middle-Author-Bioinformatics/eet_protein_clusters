"""Read saved domain coordinates and map query features onto coordinate residues."""
from collections import defaultdict
import csv
from pathlib import Path
import re

import protein_motifs
import structure_followup as io

HEME_PATTERNS = {'cxxch': 'CXXCH', 'cxxxch': 'CXXXCH', 'cxxxxch': 'CXXXXCH',
                 'cx14ch': 'CX14CH', 'cx15ch': 'CX15CH', 'heme_b': 'Heme-b-associated pattern'}


def domain_table(sequence_results, supplied=None):
    """Prefer the collection-wide table, without silently choosing a replicate."""
    if supplied:
        path = Path(supplied).resolve()
        if path.is_file():
            return path
        if not path.is_dir():
            raise ValueError(f'Domain results not found: {path}')
        base = path
    elif sequence_results:
        base = Path(sequence_results)
    else:
        return None
    for parent in [base / 'domains', base]:
        for name in ['domain_hits.tsv', 'protein_architectures.tsv']:
            if (parent / name).is_file():
                return parent / name
    hits = sorted(base.rglob('domain_hits.tsv'))
    if not hits:
        hits = sorted(base.rglob('protein_architectures.tsv'))
    if len(hits) > 1:
        raise ValueError('Several domain tables found; select one with --domains /path/to/domain_hits.tsv')
    return hits[0] if hits else None


def read_domains(path, lengths):
    result = defaultdict(list)
    if path is None:
        return result
    with Path(path).open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        columns = set(reader.fieldnames or [])
        if not {'protein_id'}.issubset(columns):
            raise ValueError(f'No protein_id column in {path}')
        architectures = 'architecture' in columns and not {'start', 'end'}.issubset(columns)
        if not architectures and not {'start', 'end', 'accession'}.issubset(columns):
            raise ValueError(f'Domain table needs start/end/accession or an architecture column: {path}')
        seen, matching = set(), 0
        for line, row in enumerate(reader, 2):
            pid = row['protein_id']
            if pid not in lengths:
                continue
            matching += 1
            if not architectures and 'selected' in columns:
                selected = row['selected'].strip().lower()
                if selected in {'false', '0', 'no'}:
                    continue
                if selected not in {'true', '1', 'yes'}:
                    raise ValueError(f'Invalid selected flag in {path}:{line}')
            calls = []
            if architectures:
                labels = {}
                for part in row.get('architecture_names', '').split(';'):
                    match = re.fullmatch(r'(.*?) \(([^()]*)\)@(\d+)-(\d+)', part.strip())
                    if match:
                        labels[match[2]] = match[1]
                for part in row['architecture'].split(';'):
                    if not part.strip():
                        continue
                    match = re.fullmatch(r'(.+)@(\d+)-(\d+)', part.strip())
                    if not match:
                        raise ValueError(f'Invalid domain architecture in {path}:{line}: {part}')
                    calls.append((match[1], labels.get(match[1], match[1]), match[2], match[3]))
            else:
                calls.append((row['accession'], row.get('model_name') or row.get('name') or row['accession'], row['start'], row['end']))
            for accession, name, start, end in calls:
                try:
                    start, end = int(start), int(end)
                except ValueError as exc:
                    raise ValueError(f'Invalid domain coordinates in {path}:{line}') from exc
                if not 1 <= start <= end or (lengths[pid] and end > lengths[pid]):
                    raise ValueError(f'Domain outside query sequence in {path}:{line}: {pid} {start}-{end}')
                key = (pid, accession, start, end)
                if key in seen:
                    continue
                seen.add(key)
                result[pid].append(dict(kind='domain', accession=accession, label=name, start=start, end=end,
                                        selection='selected' if architectures or 'selected' in columns else 'reported'))
        if matching == 0 and reader.line_num > 1:
            raise ValueError(f'Domain table has no protein IDs in common with the structure results: {path}')
    for calls in result.values():
        calls.sort(key=lambda call: (call['start'], call['end'], call['accession']))
    return result


def align_positions(query, model):
    """Project 1-based query positions onto ordered CA atoms, never PDB numbering.

    Ambiguous optimal gap placements are not presented as an exact projection.
    Substitutions remain mapped and are reported separately from identical sites.
    """
    if query == model:
        return dict(status='exact', model_to_query=list(range(1, len(model) + 1)),
                    identical=list(range(len(model))), identity=1.0, query_coverage=1.0)
    from Bio.Align import PairwiseAligner
    aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-1,
                              open_gap_score=-10, extend_gap_score=-0.5)
    alignments = iter(aligner.align(query, model))
    alignment = next(alignments)

    def positions(item):
        mapping = [None] * len(model)
        for (qstart, qend), (mstart, mend) in zip(*item.aligned):
            for q, m in zip(range(qstart, qend), range(mstart, mend)):
                mapping[int(m)] = int(q) + 1
        return mapping

    mapping = positions(alignment)
    alternative = next(alignments, None)
    if alternative is not None:
        return dict(status='ambiguous_alignment', model_to_query=[], identical=[],
                    note='Several equally scoring alignments place residues differently; 3D feature projection is disabled.')
    paired = [(i, q) for i, q in enumerate(mapping) if q is not None]
    same = [i for i, q in paired if query[q - 1] == model[i] and query[q - 1] != 'X']
    identity = len(same) / len(paired) if paired else 0
    if identity < .5:
        return dict(status='low_similarity', model_to_query=[], identical=[], identity=identity,
                    note='Query and coordinate sequence are too different for a reliable feature projection.')
    return dict(status='aligned_template', model_to_query=mapping, identical=same,
                identity=round(identity, 6), query_coverage=round(len(paired) / len(query), 6),
                note='Query features projected through a sequence alignment; template substitutions and absent residues are reported.')


def attach_features(data, analysis, sequence_results=None, fasta=None, domains=None):
    """Enrich an atlas payload in memory; no searches or source files are changed."""
    root = Path(analysis).resolve()
    config = io.read_json(root / 'workflow.json') if (root / 'workflow.json').is_file() else {}
    if sequence_results is None and config.get('annotations_file'):
        sequence_results = Path(config['annotations_file']).parent
    retrieval = Path(config['retrieval_directory']) if config.get('retrieval_directory') else None
    if fasta:
        fasta_path = Path(fasta).resolve()
        if not fasta_path.is_file():
            raise ValueError(f'Query FASTA not found: {fasta_path}')
    else:
        candidates = [retrieval / 'queries.unique.faa'] if retrieval else []
        candidates += [root.parent / 'proteins.faa']
        fasta_path = next((path for path in candidates if path.is_file()), None)
    sequences = io.read_fasta(fasta_path) if fasta_path else {}
    aliases = {}
    audit = retrieval / 'input_audit.tsv' if retrieval else None
    if audit and audit.is_file():
        aliases.update({r['query_id']: r.get('representative_query') for r in io.read_tsv(audit)})
    saved = root / 'retrieval_results_original.json'
    if saved.is_file():
        aliases.update({r['query_id']: r.get('representative_query') or aliases.get(r['query_id']) for r in io.read_json(saved)})
    lengths = {r['protein_id']: int(r.get('query_length') or 0) for r in data['proteins']}
    query_sequences = {}
    for row in data['proteins']:
        pid = row['protein_id']
        sequence = sequences.get(pid, sequences.get(aliases.get(pid)))
        if sequence is not None:
            sequence = sequence.rstrip('*')
            if row.get('sequence_sha256') and io.sha256(sequence.encode()) != row['sequence_sha256']:
                raise ValueError(f'Query FASTA sequence differs from the prepared sequence: {pid}')
            if lengths[pid] and lengths[pid] != len(sequence):
                raise ValueError(f'Query length differs from the prepared sequence: {pid}')
            query_sequences[pid] = sequence
            lengths[pid] = len(sequence)
    table = domain_table(sequence_results, domains)
    calls = read_domains(table, lengths)
    models = {m['id']: m for m in data['models']}
    cache, features = {}, {}
    for row in data['proteins']:
        pid = row['protein_id']
        sequence = query_sequences.get(pid)
        feature = dict(length=lengths[pid], sequence_available=sequence is not None,
                       domains_available=table is not None, domains=calls.get(pid, []), motifs=[])
        if sequence:
            _, matches = protein_motifs.characterize(sequence)
            feature['motifs'] = [dict(m, kind='motif', label=HEME_PATTERNS[m['motif']])
                                 for m in matches if m['motif'] in HEME_PATTERNS]
        model = models.get(row.get('model_id'))
        backbone_sequence = model.get('backbone', {}).get('sequence') if model else None
        if sequence and backbone_sequence:
            key = (sequence, backbone_sequence)
            if key not in cache:
                cache[key] = align_positions(*key)
            feature['mapping'] = cache[key]
        else:
            feature['mapping'] = dict(status='no_model' if not model else 'query_sequence_unavailable',
                                      model_to_query=[], identical=[])
        features[pid] = feature
    provenance = dict(coordinates='1-based inclusive positions on the original query sequence',
                      query_fasta=str(fasta_path) if fasta_path else None,
                      query_fasta_sha256=io.file_hash(fasta_path) if fasta_path else None,
                      domain_table=str(table) if table else None,
                      domain_table_sha256=io.file_hash(table) if table else None,
                      proteins_with_query_sequence=len(query_sequences),
                      proteins_with_domain_positions=len(calls),
                      proteins_with_motifs=sum(bool(f['motifs']) for f in features.values()),
                      mapping='Global sequence alignment: match 2, mismatch -1, gap open -10, gap extension -0.5; ambiguous placements disabled',
                      motif_note='Putative sequence patterns from the existing FeGenie/MHCscan rules; not observed bound hemes.')
    data['features'] = features
    data['metadata']['features'] = provenance
    return data
