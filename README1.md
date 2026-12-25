# Protein clustering and cluster-specific domain profiles

**Simple per-cluster CSVs from saved results:** [CSV_EXPORT.md](CSV_EXPORT.md)
documents `export_cluster_csvs.py`. Export one row per protein with its top NR
product, NR hit organism, `|`-separated domain names/accessions, and canonical
CXXCH heme-motif counts. It reads existing tables and protein FASTAs, needs only
Python's standard library, and runs no searches,
clustering, alignments, or trees. New `protein_pipeline.py` runs also write these
files automatically in `cluster_csvs/`.

**Draft gene/product labels from those CSVs:**
[CSV_CLUSTER_PREDICTIONS.md](CSV_CLUSTER_PREDICTIONS.md) documents
`predict_cluster_annotations.py`. This optional OpenAI Responses API helper
writes `cluster,predicted_gene,predicted_product,notes` using model reasoning
over the CSV rows and observed label frequencies. The prompt prioritizes common
assigned names, resolves synonyms/ties using evidence, requests short factual
notes, and examines same-protein heme/surface combinations. Accepted model
values are not overwritten by local votes or preset notes. API mode supports
dry runs and cached resuming; `--force` requests fresh inference.
Only CSV evidence is sent; no sequences or searches. It reuses the existing
API transport, needs no SDK, and never runs automatically within the pipeline.
Existing exports have no explicit gene symbols: the model can infer a conventional
gene from the dominant product/domain evidence, or return `unknown` when ambiguous.
`--local-only` remains a separate deterministic counting utility and does not
generate an LLM interpretation.

**End-to-end protein-family workflow:** [PROTEIN_WORKFLOW.md](PROTEIN_WORKFLOW.md)
documents `protein_pipeline.py`: one protein FASTA -> MCL (inflation 2) -> NR
annotations -> Pfam (default) or CDD -> one protein/domain presence-absence table
per cluster -> MAFFT alignments, audited HMM curation, family HMMs, and FastTree
protein trees. It also connects the existing similarity and domain networks.
MAFFT and FastTree are the additional executables; profile construction uses the
already required PyHMMER. Tiny or uninformative families are explicitly flagged.

Standalone analyses for an already selected collection of candidate EET-related proteins:

1. **cluster_proteins.py**: protein FASTA -> DIAMOND all-versus-all similarity ->
   MCL clustering -> one FASTA per cluster, including singletons.
2. **cluster_domains.py**: a single protein FASTA **or** cluster FASTA folder ->
   Pfam/custom HMM searches -> domain prevalence, repeated-domain statistics and
   within-protein co-occurrence networks. Single-file mode does not require clustering.

**CDD analysis:** [CDD.md](CDD.md) documents `download_cdd.py` and `cluster_cdd.py`.
Download a checksummed NCBI CDD snapshot, then produce the same cluster/collection
domain summaries and interactive networks using RPS-BLAST and rpsbproc. CDD model
names, hit types, source databases and NCBI links remain distinct from Pfam HMM
results. Install the optional Conda packages `blast` and `rpsbproc` for these searches.

**Genome-folder workflow:** [GENOME_WORKFLOW.md](GENOME_WORKFLOW.md) documents
`genome_pipeline.py`: gene extraction -> clustering -> domains -> SignalP 4 and
Phobius evidence, plus per-protein FeGenie/MHCscan motif counts. An existing SignalP
Conda environment and MHCscan Phobius folder can be used directly; PSORTb/LipoP
are skipped by default.
It retains complete proteomes and uses explicit Gram metadata.

Keep the repository modules and network viewer templates together when running the scripts. No genome coordinates, earlier EET
wrapper, FeGenie checkout, or web submission is required. No new EET activity
classification is made. These scripts also work for other preselected protein sets.

**Interactive HTML networks:** [NETWORKS.md](NETWORKS.md) covers protein identity/MCL
views and named-domain co-occurrence communities, including regenerating existing
results without searches, clickable Pfam entries, and searchable/downloadable
protein lists for each domain or co-occurring domain pair.
`network_reports.py --protein-fastas /path/to/annotated_clusters` imports updated
header descriptions into those lists while preserving IDs and the saved analysis.
Protein lists show cluster IDs; a **Highlight cluster** selector outlines the
domains present in a chosen protein cluster. For single-FASTA domain results,
`--clustering` attaches the saved MCL membership during report-only regeneration.

**NR annotation of cluster FASTAs:** [NR_ANNOTATION.md](NR_ANNOTATION.md) documents
`annotate_clusters_nr.py`: one DIAMOND search of all cluster proteins followed by
same-named FASTAs with top-hit descriptions appended to the original headers.
The script also runs independently with Python's standard library and DIAMOND.

**Draft cluster labels with an LLM:** [LLM_ANNOTATION.md](LLM_ANNOTATION.md) documents
`summarize_clusters_llm.py`, a standalone OpenAI API script that synthesizes existing
header annotations into one conservative label per file, with conflicts and
limitations. It supports dry runs, optional NR alignment statistics and resumable
requests. No amino-acid sequences are sent, and no new function is established.

## 1. Install on TheBelly / Linux

After unzipping this package, enter its directory. The simplest installation is a
separate Conda environment; no sudo is needed:

```bash
conda create -n eet-clusters --override-channels \
  -c conda-forge -c bioconda \
  python=3.11 mcl diamond biopython pyhmmer networkx matplotlib
conda activate eet-clusters

mcl --version
mcxload --version
diamond version
python -c "import Bio, pyhmmer, networkx, matplotlib; print('Python dependencies OK')"
```

Alternatively:

```bash
conda env create -f environment.yml
conda activate eet-clusters
```

MCL's own README recommends package-manager installation and explains that its
GitHub development tree requires additional build machinery and cimfomfa. You do
not need to compile that tree for these scripts. See
https://github.com/micans/mcl#installation-mcl-versions-and-linux-packages.

For **standalone domain profiling**, only the Python dependencies are needed.
You can use an existing Python environment or create a fresh one:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The same requirements file also works in an existing clustering environment.
`mcl`, `mcxload` and `diamond` are required only by `cluster_proteins.py`.
Keep `common.py`, `domain_reports.py`, `interactive_network.py`, `network_viewer.html`
and `network_viewer.js` next to `cluster_domains.py` when copying it elsewhere.

PyHMMER includes the HMMER search engine, so domain profiling does not require a
separate `hmmsearch` executable or `hmmpress`. No restricted localization software
is required. MCL and DIAMOND remain independently installed external programs;
no third-party executable or model is distributed in this package.

## 2. Cluster the proteins

```bash
python cluster_proteins.py \
  --input /path/to/eet_candidates.faa \
  --output /path/to/eet_mcl \
  --threads 32 \
  --inflation 2.0 \
  --min-identity 30 \
  --min-coverage 0.5 \
  --resume
```

Defaults:

| Parameter | Default | Meaning |
|---|---:|---|
| DIAMOND sensitivity | very-sensitive | Similarity search suitable for exploring divergent proteins |
| E-value | 1e-5 | Maximum reported/retained alignment E-value |
| Identity | 30% | Minimum identity in the qualifying HSP |
| Coverage | 50% on **both** proteins | Based on aligned sequence coordinate spans, not alignment length including gaps |
| MCL inflation | 2.0 | Starting granularity; compare 1.4, 2 and 4 when assessing stability |
| Edge weight | capped -log10(E) | Greater similarity -> greater weight; zero E-values capped at 200 |
| Repeated/directional edges | maximum weight | One symmetric edge per protein pair |
| Proteins without qualifying edges | retained | Each becomes a singleton FASTA |

DIAMOND is explicitly run with **unlimited reported targets** (`--max-target-seqs 0`)
and one best HSP per pair, avoiding an accidental top-25-neighbor network. MCL
receives an undirected sparse matrix created using `mcxload --stream-mirror`.
The protein-to-cluster output is verified to be a complete partition. A missing
non-isolated node from MCL output is an error, not silently restored as a singleton.

Higher inflation generally produces finer clusters; lower inflation coarser
clusters. Graph construction and similarity thresholds also affect the outcome.
These are sequence-similarity groups, not automatically orthologs, equivalent
functions or validated EET families. Multidomain proteins and repeats can connect
families through shared regions. The bidirectional coverage threshold reduces
short-domain bridging but does not eliminate it. Keep full protein sequences for
this first analysis; do not strip the domains you intend to study later.

To explore more divergent families, lower `--min-identity` (e.g. 25) and/or adjust
coverage deliberately; inspect the resulting architectures. Fragmented proteins
may fail the default coverage threshold. The same-family/function interpretation
requires separate validation.

### Input requirements and scale

- One protein per FASTA record; `.faa.gz` is also supported.
- IDs are the first whitespace-delimited token and must be **globally unique**.
  Namespace repeated locus IDs as `genome|locus` before concatenating genome outputs.
  Duplicate IDs fail visibly rather than merging records.
- Sequences are uppercased and terminal stop symbols removed. Internal stops,
  empty sequences and invalid protein characters are rejected.
- Original IDs and full headers are restored in cluster FASTAs. Identical sequences
  with different IDs remain separate records and contribute separately to prevalence.
  Deduplicate first if that is your intended sampling unit; duplicated strains or
  overrepresented taxa can affect every downstream frequency.
- The graph edge-deduplication table is on disk in SQLite; sequences are accessed
  by file offsets when cluster FASTAs are written. MCL still needs RAM for its sparse
  graph, and all-versus-all searches can create very large temporary/alignment files.
- `--block-size 0.4` reduces DIAMOND's memory and temporary disk use. It does not put a hard total-memory
  limit on DIAMOND, MCL, or the operating system. Threads are configurable.

### Temporary storage and disk-full errors

DIAMOND scratch can be much larger than the protein FASTA. Check the actual
filesystem holding `OUTPUT/work`, not only the overall `df -h` listing:

```bash
df -h MCL2/work /home/ark
df -i MCL2/work /home/ark
```

Free bytes, free inodes and user quotas can each limit writes. On TheBelly the
reported root partition had only 8.5 GB free while `/home/ark` had 1.8 TB. This does
not prove that the failed output was on root: shell `~`, symlinks and mounts need
the directory-specific check above. DIAMOND may also consume substantial scratch
before it cleans up a failed run, so free space reported after failure is not its
peak usage.

Both scripts now accept `--tmpdir DIRECTORY` (alias `--diamond-tmpdir`). The scratch
parent defaults to `$TMPDIR` when set, otherwise `OUTPUT/work`. A unique owned
subdirectory is passed to DIAMOND explicitly and removed on success or ordinary
failure; unrelated files/jobs are untouched. Abrupt termination/power loss can
still leave scratch behind. Final alignments, SQLite tables, graphs and clusters
remain under `--output`, so put **both** paths on a filesystem with sufficient space:

```bash
mkdir -p /home/ark/eet_runs /home/ark/eet_scratch
python /home/ark/MAB/bin/eet_protein_clusters/cluster_proteins.py \
  --input AllMHCGenes.faa \
  --output /home/ark/eet_runs/MCL2 \
  --tmpdir /home/ark/eet_scratch \
  --threads 32 --inflation 2.0 --block-size 0.4 --resume
```

`--tmpdir` requires this updated version. With an earlier version, omit that flag;
DIAMOND will use the new absolute output's `work` folder. A failed DIAMOND pass
restarts; `--resume` reuses **completed, checksum-verified** searches, not partial
alignments. Changing only the scratch directory preserves a completed search.
Failed reruns invalidate the old completion stamp before overwriting hit files.
Only this run's newly created scratch directory is cleaned, never old user files.

The wrapper keeps its established block-size default 2.0 for compatibility.
DIAMOND's upstream default for very-sensitive/ultra-sensitive mode is 0.4; lowering
it reduces temporary space/memory but can slightly change alignment results, and
therefore invalidates the search cache. The scratch location itself does not change
search parameters. Disk-free snapshots and the scratch path are logged and recorded
in the manifest; no fixed free-space value guarantees that a large all-versus-all
search will fit. See the [official DIAMOND resource options](https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options#memory--performance-options).

### Clustering outputs

```text
eet_mcl/
  clusters/cluster_000001.faa
  clusters/cluster_000002.faa
  ...
  membership.tsv          # original protein IDs and cluster labels
  cluster_summary.tsv     # sizes and length distributions
  id_mapping.tsv          # safe internal IDs -> original IDs/full headers
  manifest.json           # versions, input/script hashes, parameters, commands
  run.log
  work/                    # DIAMOND hits/database, graph, MCL result, raw logs, caches
```

Cluster names are sorted by decreasing size, then first input-record index.
All singletons get their own FASTA. For a very large number of singletons this
can create many small files; the membership table is the compact authoritative map.

`--resume` reuses an identical, checksum-verified DIAMOND result. Changing inflation,
identity/coverage filters or edge weighting rebuilds the graph and cluster FASTAs;
changing the input, search sensitivity, search E-value, block size, DIAMOND version
or thread setting invalidates the search cache. Save independent runs in different
output folders if comparing clusterings. Existing generated `cluster_*.faa` files
are replaced during a recomputation so stale clusters cannot enter script 2.
`--force` explicitly recomputes an existing output folder.

An optional `--hits existing_hits.tsv` bypasses DIAMOND. This must contain the
following **custom 12 columns**, with ORIGINAL protein IDs:

```text
qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen
```

This is **not** the default BLAST 12-column order. For example, generate it with
`diamond blastp --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen`.
Each HSP is filtered independently; multiple HSPs are not pooled into coverage.
The script's own `work/diamond_hits.tsv` uses safe INTERNAL IDs and is reused via
`--resume`, not passed as an original-ID `--hits` file. MCL/mcxload are still needed.

## 3. Download a broad domain database

For your exploratory EET collection, start with **all Pfam families**, rather
than restricting the search to the six surface-associated families from the earlier
wrapper. That can reveal cytochrome, binding, enzyme, membrane and uncharacterized
domains across different clusters.

```bash
mkdir -p databases
wget -O databases/Pfam-A.hmm.gz \
  https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
wget -O databases/Pfam.version.gz \
  https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam.version.gz
gunzip -c databases/Pfam-A.hmm.gz > databases/Pfam-A.hmm
gunzip -c databases/Pfam.version.gz > databases/Pfam.version.txt
cat databases/Pfam.version.txt
```

The full library is a large download and the uncompressed file is much larger.
Keep the exact HMM file, release text and resulting manifest to reproduce results;
`current_release` may change in future. Model accessions/versions and actual
thresholds are recorded in `model_inventory.tsv`; the HMM SHA256 is in the manifest.
The release-text file is retained alongside your database, not inferred from a filename.

A custom concatenated HMM database can be supplied instead. Gathering thresholds
are used whenever available, with both sequence and domain GA criteria. A model
without GA fails early unless you explicitly supply a fallback such as
`--domain-evalue 1e-5`, applied to sequence and independent-domain E-values.
GA models still use GA when this fallback is supplied. Duplicate accessions or
multiple versions of the same family in one database are rejected to avoid double
counting the same family as separate domains.

## 4. Profile domains and generate networks

### Standalone protein FASTA

You can profile an arbitrary protein collection directly, without running
`cluster_proteins.py` or installing MCL/DIAMOND:

```bash
python cluster_domains.py \
  --input /path/to/eet_proteins.faa \
  --hmm databases/Pfam-A.hmm \
  --output /path/to/eet_protein_domains \
  --threads 32 \
  --resume
```

`.faa.gz` inputs work as well. `-i` is shorthand for `--input`; the existing
`--clusters` spelling remains an alias for compatibility. Input type is detected
from whether the path is a file or directory.

All proteins in the file form **one collection**. Prevalence uses every input
protein, including those with no detected domains. Repeats, overlap handling,
gathering thresholds, raw hits and within-protein co-occurrence use the same
analysis as folder mode. No sequence clustering is performed or inferred.

Standalone mode has a collection-specific output schema and report:

- `collection_summary.tsv`: dataset name, total/annotated/unannotated protein counts,
  domain-family and copy counts, and co-occurrence-pair count.
- `domain_prevalence.tsv`: domain accession/name, `total_proteins`,
  `proteins_with_domain`, `fraction_proteins`, `percent_proteins`, copy counts,
  `mean_copies_per_protein` and `mean_copies_when_present`.
- `cooccurrence_edges.tsv`: within-protein pairs with `fraction_proteins`, Jaccard,
  lift and conditional probabilities.
- `domain_hits.tsv`, `protein_architectures.tsv` and `id_mapping.tsv` contain no
  artificial cluster column. Original protein identifiers remain intact.
- `domain_network.graphml` uses `dataset` and `total_proteins` metadata and
  `fraction_proteins` node/edge attributes.
- `domain_prevalence.svg`: percentage-based chart of the 30 most prevalent domain
  families, with protein counts. All detected families are in the searchable table.
- `index.html`: collection-wide metric cards, domain breakdown, prevalence chart
  and embedded within-protein network, rather than a one-row cluster index.

All files are written directly at the output root: standalone mode creates no
`clusters/` directory, no `cluster_summary.tsv`, and no outside-cluster comparison
columns. `--no-plots` suppresses both SVGs but retains tables, GraphML and the report.
The filename stem identifies the dataset in the summary/report; no clustering is
performed or implied. Folder mode retains its existing per-cluster schema.

The manifest records `input_mode=proteins` for single-file inputs and
`input_mode=clusters` for folders. When switching modes with `--resume`, obsolete
generated summaries, plots and generated subfolders are removed so the directory
reflects the current input mode. Unrelated user-added files are not removed.

Use a separate output directory that does not contain your input protein files.

### Existing cluster folder

```bash
python cluster_domains.py \
  --clusters /path/to/eet_mcl/clusters \
  --hmm databases/Pfam-A.hmm \
  --output /path/to/eet_cluster_domains \
  --threads 32 \
  --resume
```

Every protein is searched. For folder inputs, the script searches the **combined
collection once** and aggregates results by cluster, rather than launching a
complete Pfam scan for every small cluster. This shares the same target-database
size for all E-values. Single-file inputs use the whole input file as the target database.
It reads HMMs in batches; by default the digital protein sequences are held in RAM.
`--low-memory` streams protein targets from disk, trading memory for repeated I/O.
`--model-batch-size` controls the number of HMMs in memory at a time.

`--resume` reuses a checksum-matching completed HMM search; summaries/plots are
regenerated. The key includes protein content, cluster membership/file content,
model file, fallback threshold, PyHMMER version and the normalization/search-core code.
Presentation changes do not invalidate an otherwise identical search. Changing
cluster names/membership invalidates the mapping cache. Interrupted HMM searches
are rerun; only **completed** scans are cached. Logs and an in-progress manifest
remain after a failure; no successful manifest is written for an incomplete run.
Completed searches from the published version 1.1.0 are also recognized and migrated
when the original search key and raw/database checksums match. To regenerate native
collection outputs from that version, update the scripts and rerun the same command
with the same input, HMM and output directory plus `--resume`. This avoids a fresh
Pfam scan. Modified inputs/models/search settings or a missing/corrupted cache
require a new search; `--force` always requests one.

### What "domain propensity" means here

For each cluster and domain:

- **Proteins with domain / all proteins in cluster**: prevalence (fraction and percent).
- Total domain copies: repeated domains count individually here.
- Mean copies per cluster member and mean copies among domain-positive members.
- For folder mode only: prevalence outside the cluster and a descriptive ratio against that background.

For example, if 12 of 20 proteins carry SLH, prevalence is **60%**, even if those
12 proteins together contain 36 SLH repeats. The copy count is 36 and copies per
positive protein is 3. Proteins with no detected domain remain in the denominator.
A missing hit is "not detected under these models/thresholds", not proof that the
protein lacks the domain or has no EET function.

The outside-cluster ratio is descriptive, **not** a statistical enrichment test:
sequence clustering, phylogeny and duplicated/overrepresented samples violate a
naive independence assumption. `Inf` indicates no observed outside-cluster copies;
`NA` means there are no proteins outside this cluster. These comparison columns
are omitted entirely for standalone FASTA input.

### Network definition

- Node = distinct domain accession/version. Size = prevalence in that cluster.
- Edge = two different domains found in the **same individual protein** within that cluster.
- Edge table: number of proteins with both, cluster fraction, Jaccard similarity,
  lift, and both conditional probabilities. Figure line width represents Jaccard.
- Repeated copies of the same domain count **once per protein** for an edge.
  A protein carrying A-A-B adds one A-B co-occurrence, not two.
- A domain found only in one cluster member and another found only in a different
  member does not create an edge. A cluster with one detected domain has a node
  and no edges; domain-negative clusters have an empty network and a plot annotation.

These networks describe protein architectures. They do not infer protein-protein
interactions, operons, genomic proximity, surface exposure or EET activity.

By default, strongly overlapping matches from different models are resolved using
a **conservative greedy heuristic**, choosing lower independent E-value, then higher
bit score, and suppressing overlaps covering at least 50% of the shorter hit.
Repeated non-overlapping copies of the same domain are retained. All threshold-
passing raw hits and selection/exclusion reasons remain in `domain_hits.tsv`.
This is **not PfamScan's curated clan/nesting algorithm**; E-values are only a
ranking heuristic and legitimate nested domains can be suppressed. Use
`--overlap-policy all` to retain all matches in summaries for architecture review,
and inspect raw coordinates before interpreting such edges.

Useful options:

```bash
# Reduce weak/single-protein edges in graphs; complete pair table is still retained
python cluster_domains.py -i eet_mcl/clusters --hmm databases/Pfam-A.hmm \
  -o eet_cluster_domains --resume --min-pair-count 3

# Explore all overlapping models and avoid rendering many thousands of SVGs
python cluster_domains.py -i eet_mcl/clusters --hmm databases/Pfam-A.hmm \
  -o domain_profiles_all --overlap-policy all --no-plots --threads 32
```

### Cluster-folder domain output layout

```text
eet_cluster_domains/
  index.html                      # local searchable cluster index
  cluster_summary.tsv             # sizes, fractions annotated, domain/edge counts
  domain_prevalence.tsv           # long-format per-cluster/domain summaries
  protein_architectures.tsv       # every protein, ordered repeated domain hits
  domain_hits.tsv                 # raw threshold-passing hits + overlap decisions
  model_inventory.tsv            # versions, GA/fallback settings
  id_mapping.tsv
  manifest.json
  run.log
  clusters/<cluster>/
    domain_prevalence.tsv
    cooccurrence_edges.tsv
    domain_network.graphml        # open in Cytoscape/Gephi
    domain_network.svg            # scalable figure; omitted with --no-plots
  work/                           # normalized sequences, raw domtblout, SQL/cache
```

Single-FASTA output uses the flat collection layout described above.

Open `index.html` locally. Keep the folder together so its links work. Network SVGs
are standalone vector images. To keep dense figures legible, plots show at most
60 of the most prevalent nodes and 300 strongest qualifying edges by default;
the figure title states shown/total counts. GraphML retains all domain nodes and
all edges passing `--min-pair-count`; the edge TSV retains **all** observed pairs.
TSVs are the complete data, including families absent from the displayed subgraph.
Domain-negative rows are present in `cluster_summary.tsv` and protein architectures;
`domain_prevalence.tsv` is sparse and lists only detected domains.

## Validation and references

See `VALIDATION.md` for tests and exactly which external programs were run.
The scripts do not include an experimental EET positive/negative benchmark.

Primary documentation consulted:

- MCL: https://github.com/micans/mcl
- MCL protein-network protocols: https://micans.org/mcl/man/clmprotocols.html
- DIAMOND output, sensitivity and target-limit options:
  https://github.com/bbuchfink/diamond/wiki/3.-Command-line-options
- PyHMMER search/GA API:
  https://pyhmmer.readthedocs.io/en/stable/api/hmmer/profile.html
- Official Pfam data: https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/

For publication, cite MCL (van Dongen 2008) and the protein-family application
(Enright, van Dongen & Ouzounis 2002), plus DIAMOND, HMMER/PyHMMER and Pfam for the
analyses actually used. Keep the manifests and chosen thresholds with the results.

## Family evidence report from saved cluster predictions

`predict_cluster_annotations.py` now produces an offline HTML network/table with
structured surface-domain, canonical heme-motif and domain-prevalence fields.
Use `--report-only` to refresh existing predictions without API requests or
rerunning searches. Retained DIAMOND protein-pair identities organize MCL-family
nodes; this is not genome ANI. Functional colors and reversible, configurable
evidence highlights preserve the model-generated names. See
[CLUSTER_EVIDENCE_REPORT.md](CLUSTER_EVIDENCE_REPORT.md) for commands and rules.

The companion `OUTPUT_STEM_sequences.html` provides **one dot per protein,
colored by MCL cluster**, with a cluster selector and protein-specific annotation,
domain and motif details. All sequence dots remain. The default overview uses
≥35% identity, five strongest matches per protein and a connectivity backbone.
Full available matches remain in CSV. See [BALANCED_NETWORK.md](BALANCED_NETWORK.md)
for the fast default and explicit dense all-edge display. Both reports can be regenerated with
`--report-only` and no API key. Use the actual saved prediction CSV at `--output`.

The default `protein_pipeline.py` now includes the family and sequence evidence
reports in its output index. Use `--rebuild-clustering-work` on an existing
completed run to restore the full protein-similarity graph while preserving MCL
memberships and skipping NR, domains, alignments, HMMs and trees. Missing raw
alignments require only the protein-versus-protein DIAMOND search. Use
`--refresh-reports` for a completely search-free refresh. Neither mode calls an
LLM API. Exact recovery commands and cache-retention guidance are in
[PROTEIN_WORKFLOW.md](PROTEIN_WORKFLOW.md#default-evidence-reports-and-recovery-after-deleting-clusteringwork).

## Focused family screening and PDB structures

The family/sequence reports open on All families. The sequence view uses the
balanced overview above; evidence selections highlight without hiding proteins.
Candidate highlights distinguish same-protein heme + surface evidence, supported
DNA/RNA/chaperone functions, and unresolved functions. Function groups also
include a surface-domain detected/not-detected facet. All other nodes and lines
remain plotted; tables and CSV downloads list highlighted records. Strongly supported alternative functions and alternative redox families
have separate views and audited decision tables; no source proteins are deleted.
Use `--family-decisions` for explicit reviewer retain/exclude/review decisions.
Dot dragging is disabled and positions remain fixed across filtering; layouts
are schematic, as in common Cytoscape layouts, not calibrated identity distances.

`find_pdb_structures.py` optionally looks up experimental PDB sequence matches
from FAA proteins, retains embedded GenBank/RefSeq accessions, distinguishes
identical sequences from partial/homolog templates and can download mmCIFs.
Focused longest-representative lookup is available for large collections. Use
`--structures` when refreshing reports to attach these structural observations
without automatically transferring function. See
[FAMILY_TRIAGE_STRUCTURES.md](FAMILY_TRIAGE_STRUCTURES.md) for exact commands,
policy definitions, curation workflow, interpretation and API behavior.


## Independent representative search (Cytoscape workflow comparison)

The final Gram-positive section of the supplied historical workflow used
`mmseqs cluster`, extracted representatives, and performed a **separate**
representative-versus-representative `mmseqs search`. This is different from
plotting the filtered MCL input graph. `representative_network.py` adds that
comparison without changing the existing family/sequence reports, annotations
or MCL assignments. It can optionally generate separate MMseqs2 families.
See [REPRESENTATIVE_NETWORK.md](REPRESENTATIVE_NETWORK.md) for the source audit,
installation, commands, identity/coverage caveats and exact outputs.
