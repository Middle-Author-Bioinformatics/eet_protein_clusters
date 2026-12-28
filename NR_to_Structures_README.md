# NR to structures

Search a protein FASTA against an existing local NR DIAMOND database, walk down
the ranked qualifying hits, and download the first acceptable PDB or AlphaFold
structure for each query. A direct alignment to the downloaded coordinate
chain verifies its identity and coverage against the original query.

## Install

Linux/macOS, Python 3.9 or later, DIAMOND, requests, and Biopython 1.81 or later.
A separate environment avoids changing your ESMFold installation:

```bash
conda create -n nr-structures -c conda-forge -c bioconda \
  python=3.11 diamond biopython requests -y
conda activate nr-structures
```

Put `nr_to_structures.py` in your working folder or `~/bin`.

## Run

Replace the input and database names with your actual FASTA and existing NR
DIAMOND database. No query structures or complete AlphaFold download are needed.

```bash
python nr_to_structures.py \
  -i proteins.faa \
  --db nr.dmnd \
  -o protein_structures \
  -t 40 \
  --min-identity 95 \
  --min-query-cover 95 \
  --min-target-cover 95 \
  --max-hits 100
```

The three percentage thresholds apply BOTH to the NR alignment and to a fresh
alignment between the query and the actual downloaded coordinate chain.
NR coverages are HSP spans; structure coverages count query/chain residues
paired to observed C-alpha residues. Structure identity includes alignment gaps
in its denominator. A short matching PDB domain cannot qualify as a full
query-length structure.

Useful options:

| Option | Default | Meaning |
| --- | --- | --- |
| `--min-identity` | 95 | Minimum identity, in percent |
| `--min-query-cover` | 95 | Minimum query coverage, in percent |
| `--min-target-cover` | 95 | Minimum NR-subject and coordinate-chain coverage |
| `--max-hits` | 100 | Maximum qualifying NR subjects examined per query |
| `--prefer` | pdb | Try PDB before AlphaFold within each NR hit; alternative: alphafold |
| `--format` | cif | Coordinate format; alternative: pdb |
| `--min-plddt` | 0 | Optional minimum mean AlphaFold pLDDT; e.g. 70 |
| `--workers` | 4 | Concurrent structure lookups/downloads, maximum 8 |

For example, append `--format pdb --min-plddt 70` to request PDB-format
coordinates and exclude AlphaFold models with mean pLDDT below 70. There is
no automatic confidence cutoff unless you set one. Use `--help` for all options.

## What happens

1. Validate FASTA identifiers and sequences. Remove a terminal translation stop
   (`*`) and record that change. Reject duplicate identifiers and internal stops.
   Collapse identical sequences for searching; preserve all original query IDs.
2. Run DIAMOND blastp with `--sensitive`. Retain up to 100 qualifying subjects
   per unique query by default, ordered by bit score, then E-value and identity.
   `hit_rank` is the rank among qualifying subjects after filtering.
3. Read available NR aliases. Handle GenBank, RefSeq, UniProt, and direct PDB
   identifiers. Batch-map NCBI protein IDs to UniProt, also trying versionless
   identifiers. Check available mapped records and structures in source order.
4. For each NR rank, try PDB chains from PDBe/SIFTS and AlphaFold models from
   the current prediction API. Download the API's actual model URL rather than
   assuming an AlphaFold version. Preserve complete coordinate files.
5. Parse the first coordinate model, identify the mapped chain, and align its
   observed amino-acid sequence to the original query with local BLOSUM62
   alignment (gap open -10, extension -0.5). Accept only when all thresholds pass.
   Continue to the next structure or NR subject when validation/download fails.
6. Copy the first acceptable file into `structures/`, named for each input query.
   Save provenance, validated chain, identity, coverage, and confidence metadata.

The script sends public NR accession identifiers to lookup services. It does
not send your query sequences to an online prediction service.

## Outputs

| Output | Contents |
| --- | --- |
| `structures/` | One accepted CIF/PDB file for each matched input query |
| `results.tsv` | One row per input query: status, NR rank/hit, source, chain, actual sequence identity/coverage, confidence, file, URL |
| `unresolved.faa` | Queries without an acceptable downloaded structure |
| `nonexact_queries.faa` | Unresolved queries plus queries represented by a nonexact template; useful for later prediction of the exact sequences |
| `input_audit.tsv` | Original headers, unique-sequence representatives, lengths and input normalization notes |
| `candidate_checks.tsv` | Candidate decisions, rejected partial chains, and lookup/download errors |
| `diamond_hits.tsv` | DIAMOND search output; `diamond.log` contains its progress |
| `summary.json` | Final counts |
| `run.log` | Pipeline progress, mapping jobs, and warnings |
| `cache/` | Lookup snapshots and downloaded candidate coordinates, shared across repeated hits |

Query filenames begin with the original input number and a sanitized query ID.
Identical input sequences share the same search result but receive separate
named output files. The results table maps every file back to its original ID.

## Interpretation

- `matched_exact`: the selected coordinate chain contains the entire query
  sequence with the same standard amino acids.
- `matched_homolog`: identity/coverage thresholds pass, but the coordinate
  sequence differs or is incomplete. This can include the same protein with
  unresolved residues. The file is a template, not a new prediction of a
  differing query sequence. Coordinates are not mutated or remodeled.
- `no_nr_hit_passed_filters`: no NR subject qualified within the search limits.
- `no_acceptable_structure`: checked mapped candidates did not qualify.
- `no_usable_mapping`: one or more qualifying NR hits lacked usable UniProt/PDB
  mappings. This is an incomplete mapping search, not a database-wide absence.
- `lookup_error_or_limit`: service/download/validation failures, unsupported
  accession formats or candidate limits prevented a complete check. See the
  per-protein reason codes in `lookup_diagnostics.tsv` and `results.tsv`.

PDB files can contain other chains and ligands. The selected author chain is
listed in `results.tsv`; full entries are preserved rather than silently
discarding cofactors. Sequence identity does not establish model accuracy.
Confidence and experimental method/resolution are recorded where available.

The search is bounded. An unresolved query is not proof that no structure
exists. NR aliases not retained in your DIAMOND database cannot be recovered
from that database. By default, at most 100 mapped UniProt records and 50 new
structures per source are checked per NR subject; these limits are configurable.
Candidate downloads are capped at 250 MiB each. All candidate files that parse
successfully are cached, including candidates later rejected by alignment.

## Resume and reuse

To retry saved lookup failures without repeating the NR search:

```bash
python retry_structure_lookups.py -i protein_structures
```

This reconstructs and verifies the original query IDs/sequences from saved
files, preserves accepted coordinates, snapshots previous tables and retries
only mapping failures, lookup errors, candidate limits and pending records.
Negative lookups are refreshed; positive metadata and downloaded coordinates
remain cached. UniProt mapping submission now retries transient HTTP errors,
uses the advertised results URL and validates pagination before caching empty
mappings. If asynchronous mapping fails, direct UniProt cross-reference search
provides an independent retrieval route, with exact external-ID checks.

The retry widens mapped-accession/structure limits to at least 500/200, retains
the original NR search depth, and records remaining reasons and newly recovered
IDs in `retry_summary.json`. `--diagnose-only` prints the original reason counts
without network access. Original result tables and the selected retry FASTA are
saved under `retry_history/`. Refresh the follow-up prediction queue afterwards;
the retry does not change an existing atlas or start folding.

Rerun the same command to continue. Completed selected files are verified and
reused. Lookups and downloads are cached; transient request failures are not
cached as successful missing results. An expired unfinished UniProt mapping job
is resubmitted. Writes use temporary files, and simultaneous runs cannot use
the same output folder.

Changing the input, database or selection settings requires a new output folder
to avoid mixing results. For a fresh online database snapshot, also use a new
output folder. Existing output files that differ from their recorded contents
are protected from replacement.

An existing DIAMOND result can be supplied with `--hits hits.tsv` instead of
`--db`. It must have these 13 tab-separated columns, in this order:

```text
qseqid sseqid sallseqid pident length qlen slen qstart qend sstart send evalue bitscore
```

Do not reuse a result generated with stricter thresholds or fewer targets when
you want to broaden the search: rerun DIAMOND so the extra hits are available.

## Validation

Run the included offline tests:

```bash
python -m pip install pytest
python -m pytest -q test_nr_to_structures.py
```

The pipeline was also exercised with a real DIAMOND executable, a small test
database, live GenBank/RefSeq-to-UniProt mapping, and live PDB/AlphaFold downloads
in both CIF and PDB formats, including a resume check.
This verifies the workflow; it is not a full-NR benchmark for your 5,000 proteins.

## Primary API and tool documentation

- DIAMOND: https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options
- UniProt mapping: https://github.com/ebi-uniprot/uniprot-manual/blob/main/help/id_mapping_prog.md
- PDBe/SIFTS: https://www.ebi.ac.uk/pdbe/pdbe-rest-api
- AlphaFold prediction API changes: https://www.ebi.ac.uk/pdbe/news/breaking-changes-afdb-predictions-api
- RCSB downloads: https://www.rcsb.org/docs/programmatic-access/file-download-services
