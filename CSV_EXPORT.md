# Simple per-cluster annotation CSVs, without rerunning analysis

`export_cluster_csvs.py` reads **existing** NR annotations and selected Pfam or
CDD domain architectures and protein FASTAs. It writes a dedicated folder with
one CSV per cluster, including canonical heme-motif counts computed locally.
It does not run DIAMOND, MCL, HMMER, RPS-BLAST, MAFFT, FastTree, or any network
analysis, and it makes no API/network requests. Python >=3.9's standard library
is sufficient; no Conda environment or additional software is required. Keep
`annotate_clusters_nr.py` and `protein_motifs.py` beside it for the existing
FASTA/title parsing and motif definitions.

## Existing end-to-end pipeline run

```bash
python /home/ark/MAB/bin/eet_protein_clusters/export_cluster_csvs.py \
  --pipeline "$HOME/Marquette/eet/eet_families_pfam"
```

This reads `clustering/membership.tsv`, `nr_annotated/annotations.tsv`, and
`domains/protein_architectures.tsv` beneath that directory and writes
`cluster_csvs/cluster_000001.csv`, etc. Use `--output /another/folder` to change
the destination. Existing `clustering/clusters/` protein FASTAs supply motif
counts automatically. The same command works for a CDD pipeline run. Add
`--force` to refresh CSVs produced by an earlier version.

## Existing results from separate commands

For the earlier MCL2-test layout:

```bash
python /home/ark/MAB/bin/eet_protein_clusters/export_cluster_csvs.py \
  --membership "$HOME/Marquette/eet/MCL2-test/membership.tsv" \
  --nr-annotations "$HOME/Marquette/eet/MCL2-test/clusters_nr_annotated/annotations.tsv" \
  --domains "$HOME/Marquette/eet/MCL2-test/eet_cluster_domains" \
  --output "$HOME/Marquette/eet/MCL2-test/cluster_csvs"
```

Change the paths to your actual outputs. For example, a clustering run named
`DedupeGenes-mcl` uses `DedupeGenes-mcl/membership.tsv`. For CDD, point `--domains`
to its existing output folder, such as `eet_cluster_cdd`. No HMM/CDD/NR database
files or search executables are needed.

The original cluster FASTAs beside `membership.tsv` are used when present;
otherwise the annotated FASTAs beside `annotations.tsv` are used. To specify
sequences explicitly, add `--proteins /path/to/input.faa` (also accepts `.gz`) or
`--proteins /path/to/cluster_fasta_folder`. All sequence IDs must match the saved
tables. If sequences cannot be found, the exporter asks for this argument rather
than silently writing zero counts.

`--domains` also accepts the `protein_architectures.tsv` file directly. Model
names are read from its sibling `model_inventory.tsv`; older architecture tables
can supply names through their `domain_names` column. If no name is available,
the accession is retained. Saved single-FASTA domain profiles are supported when
`--membership` provides cluster assignments. For folder-mode domain results,
membership is optional: their saved `cluster` column can provide the grouping.
When membership is supplied, it is authoritative, including if proteins have
since been regrouped; the number of overridden saved group assignments is
recorded in the export manifest.

## CSV contents

```csv
protein_id,top_nr_product,top_nr_taxon,domains,heme_motif_count
protein_001,multiheme cytochrome c,Thermincola potens,"SLH [PF00395.28]|Cytochrome_c [PF00034.26]",6
protein_002,No qualifying NR hit,Unavailable,,0
```

The example is illustrative, not an annotation result for a characterized protein.

- **One row per protein**, in the saved membership order, including singletons,
  NR no-hit proteins, and proteins with no selected domains.
- **Product:** the existing best qualifying reported NR-hit description, with
  its trailing `[organism]` suffix separated into the taxon column. No hits are
  reranked and no LLM annotation is introduced. Commas, quotes and Unicode are
  handled by standard CSV quoting.
- **Taxon:** the final balanced bracketed organism string in the NR title. This
  preserves strain names or broad labels as recorded. Earlier product brackets,
  such as `[2Fe-2S]`, remain in the product. A missing organism suffix is
  `Unavailable`; title-less hits are explicitly labeled. This is title parsing,
  not a taxonomy lookup, full lineage, taxID, or identification of the query
  protein's source organism.
- **Domains:** unique selected domain names with accessions/versions, sorted by
  name/accession and separated by `|`. Repeated copies appear once here; copy
  numbers and positions remain in the original domain-hit tables. CDD retains
  its native identifiers/names. An empty list means no domains selected under
  the saved analysis thresholds, rather than proof of biological absence.
- **Heme motif count:** number of canonical **CXXCH** (`C..CH`) matches in the
  protein sequence. This reuses `protein_motifs.characterize`, counts
  non-overlapping matches case-insensitively, and records the definition/source
  provenance in the export manifest. It is not the broader MHCscan
  `CXXCH + CXXXCH` count, a count of noncanonical motifs, or measured heme binding.

The original NR table remains the source for NR accessions, scores, coverage,
ties and status. The existing presence/absence matrices are also retained.

## Validation and refreshing

The exporter requires exactly matching protein-ID sets across membership, NR
and domain tables and protein FASTAs. Missing rows are errors rather than silently interpreted as
negative results. Duplicate IDs and unsafe cluster filenames are rejected.
Saved tables are joined by IDs; FASTA IDs and valid protein characters are
checked while counting motifs, but sequence identity to prior searches is not reverified.
It therefore remains your responsibility to select outputs for the same protein
collection. All joins are validated before any CSV is written.

Use a new, dedicated output folder. To refresh an earlier export:

```bash
python export_cluster_csvs.py --pipeline /path/to/run --force
```

`--force` here only refreshes CSVs and their export manifest; it does **not**
rerun searches, clustering, alignments or trees, or modify the input tables.
Motif counts are recomputed locally. Stale CSVs listed in the preceding
export manifest are removed, while unrelated added files are retained. An
existing nonempty folder without this exporter's manifest is rejected.
`export_manifest.json` records source file hashes, row/cluster counts, missing
taxon counts, grouping provenance, script hash and generated CSV hashes.

For a separate OpenAI helper that reads these CSVs and writes one predicted
gene/product label per cluster, see [CSV_CLUSTER_PREDICTIONS.md](CSV_CLUSTER_PREDICTIONS.md).

New end-to-end `protein_pipeline.py` runs automatically create `cluster_csvs/`
after NR/domain profiling and link each CSV from the root cluster overview.
For completed runs, use this export-only command; there is no reason to rerun
the pipeline to add these files.
