# Comparing the historical Cytoscape analysis with the current EET workflow

## What the supplied scripts establish

The supplied `ReadMeMBA.txt` and `ScriptsForMAB(1).txt` describe several clustering
runs. Earlier runs use `linclust`; the **final deduplicated Gram-positive** section
uses `mmseqs cluster`. Those are different MMseqs2 workflows and should not be
conflated.

The final section documents:

```text
mmseqs createdb GramPosDedupeGenes.faa sequenceDB
mmseqs cluster sequenceDB resultDb tmp
mmseqs createsubdb resultDb sequenceDB cluSequenceDB
mmseqs search cluSequenceDB cluSequenceDB realign2DB tmp3
```

The last command is an independent search between **family representatives**.
It can retain links between different families even if the clustering algorithm
did not merge those families. It does not restrict the network to the matches
that established membership. No extra percent-identity or coverage cutoff is
specified in that search command. MMseqs2 still applies its own version-specific
search, significance and result-limit defaults: this is not a complete
all-pairs matrix and does not force the graph to be connected.

In contrast, the current main report summarizes the DIAMOND matches retained
for MCL. The user-provided runs used 35% identity and coordinate-span coverage
of at least 50% on **both** proteins. Earlier family reports initially hid edges supported by only one protein pair,
and sequence reports had a default HTML edge cap. The sequence view now uses a balanced ≥35% overview that preserves connectivity
and strong-neighbor matches, while retaining all available pairs in CSV. Family
reports include single-pair links. Missing/partial saved graphs remain explicitly
labeled. See [BALANCED_NETWORK.md](BALANCED_NETWORK.md).
The representative comparison accepts one representative pair as a real edge.
Local domain-sized alignments can therefore make the representative graph more
connected without demonstrating the same full-length architecture or function.

The original README says colors were assigned manually from common annotations.
Neither file gives Cytoscape's layout, numeric edge weight mapping, final edge
filters, software versions, nor the actual imported edge table/session. There are
also apparent transcription issues: the representative `align` line omits its
input-result database, and `createtsv` names the full sequence database as target
after a representative-to-representative search. The new helper uses valid
`convertalis` commands with matching query/target databases. These records support
a reconstruction of the intended workflow, not a claim to reproduce the exact
historical image or guarantee one connected component.

MMseqs2's default reported identity may be estimated from alignment score.
The default mode below preserves the unmodified search style shown in the notes.
`--identity-mode exact` explicitly adds `--alignment-mode 3` to calculate aligned
identity. Neither measure is genome-wide AAI or ANI. Cytoscape's spring/force
layout and this viewer are schematic; distance between dots is not a calibrated
identity axis.

Primary documentation:

- https://github.com/soedinglab/MMseqs2/wiki (search, clustering, identity and conversion)
- https://github.com/soedinglab/MMseqs2 (installation; MIT license)
- https://manual.cytoscape.org/en/stable/Navigation_and_Layout.html

## Install the optional dependency

The main pipeline does not require MMseqs2. Install it only for this comparison:

```bash
conda activate eet-clusters
conda install -c conda-forge -c bioconda mmseqs2
mmseqs version

cd ~/bin/eet_protein_clusters
git switch main
git pull --ff-only
```

The installed version, commands, effective search logs, help/defaults and file
checksums are saved. The historical version was not supplied; do not assume
current defaults equal the original defaults. Existing Python dependencies are
unchanged. No OpenAI key or API call is involved.

## First compare the network using your existing MCL families

This isolates the effect of a new representative search from the effect of a
new clustering algorithm. It is the recommended first comparison.

```bash
EET_ROOT="$HOME/Marquette/eet/GramPosMHCsDedup"
EET_RUN="$EET_ROOT/DedupeGenes-families"

python representative_network.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --run "$EET_RUN" \
  --output "$EET_RUN/representative_comparison" \
  --threads 32 \
  --resume
```

Open `representative_comparison/index.html`. It starts on **All families** to
show cross-family connectivity, and retains the familiar candidate, function,
search and cluster highlights. All context nodes/lines remain plotted; the
evidence table and CSV list the highlighted records. The Function groups menu
also contains surface-domain detected/not-detected selection. Its link returns to your detailed original family
report. The source `cluster_report.html` and `clustering/membership.tsv` are
required. If needed, generate the overview with the existing `--refresh-reports`
command; the deleted clustering SQLite work folder is not required here.

One representative is chosen per MCL family: longest sequence, then lexical
protein ID for equal lengths. To use already known representatives instead, add
`--representatives originals.faa`; IDs and sequences must exactly match the input,
with one per existing cluster. This choice is **not** guaranteed to equal the
original MMseqs2 representative. IDs and all sequences are recorded.

No additional identity or coverage filter is applied by default. To calculate
exact identity rather than the default estimate, use `--identity-mode exact`.
To compare with your MCL thresholds after searching, use
`--min-identity 35 --min-coverage 0.5`; both coverages are coordinate spans divided
by their respective full lengths. These post-search filters can be changed with
`--resume` without repeating the search. They do not recover hits discarded by
MMseqs2's own search heuristics/limits. Optional `--evalue`, `--sensitivity` and
`--max-seqs` explicitly change search settings and require a distinct search stage.

## Closer algorithm comparison: separate MMseqs2 clustering

```bash
python representative_network.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --run "$EET_RUN" \
  --cluster-method mmseqs \
  --output "$EET_RUN/mmseqs_comparison" \
  --threads 32 \
  --resume
```

This follows `createdb → cluster → createsubdb → search representatives`, with
installed clustering/search defaults except the requested thread count. New
families use `mmseqs_...` IDs in this separate output. It reads existing
`cluster_csvs` to regroup the observed NR, domain and motif evidence. It never
copies an MCL family's model-predicted gene/product onto a different MMseqs2
family. Model names are marked not inferred; automatic evidence categories are
recomputed from the members. Original MCL assignments and reports remain intact.
The crosswalk links each protein's original MCL family to its new MMseqs2 family.
It does not rerun NR, domain searches, alignments, trees, HMMs or model inference.

Use the identical original FAA to minimize input differences. The scripts alone
do not establish that all earlier motif, taxonomy, deduplication and Gram-positive
selection steps produced the same collection currently being analyzed. An exact
historical comparison still needs the original representatives, edge table,
MMseqs2 version/logs and Cytoscape session/layout settings.

## Outputs and interpretation

- `index.html`: one dot per family, existing evidence controls and fixed-layout
  interactive exploration. A link is one retained representative pair, not an
  average over family members. Line width increases with reported identity.
- `cytoscape_nodes.tsv`: family evidence plus selected protein ID and length.
- `cytoscape_edges.tsv`: source/target family, representative IDs, reported identity,
  bilateral coordinate-span coverage, alignment coordinates/columns, E-value,
  bit score, number of reported directions, and `short_local_match` when either
  coverage is below 0.5. Import these files into Cytoscape if desired.
- `representatives.faa` and `representatives.tsv`: synthetic search IDs with a
  complete mapping to original protein and family IDs.
- `membership.tsv` and `membership_crosswalk.tsv`: original or comparison members
  and the relationship to existing MCL assignments.
- `raw_mmseqs_hits.tsv`: raw directional results in the 12-column format specified
  in the manifest/script. Self-hits are omitted from network edges, not this file.
- `connectivity.tsv`: family/edge counts, connected components, isolated families
  and largest component, before interactive filtering. The old report's graph is
  included only when available, with its saved/full/preview scope. With MMseqs2
  re-clustering the family definitions differ, so this is descriptive, not a
  controlled same-node graph comparison.
- `manifest.json`, stage stamps, `search_help.txt`, `cluster_help.txt` and `work/`
  logs: settings, versions, executed/reused commands, hashes and provenance.

Reciprocal/multiple results are collapsed to the single best bit-score match
(lower E-value and deterministic coordinate tie-breaks). The raw records remain
available. The best-match coverage is not pooled across disjoint HSPs. Small,
local-domain matches are flagged, not interpreted as proof of shared function.
Disconnected families and singletons remain present; no artificial links are
added to make the graph look connected.

`--resume` reuses completed, matching checksum-validated search/clustering stages.
A changed cached stage file fails rather than being accepted silently. Use a new
comparison output directory to rebuild that snapshot. Failed/incomplete stages
get separate work folders. Output ownership checks protect existing pipeline
folders. Keep `work/` for resume/provenance.

## Validation

Tests cover deterministic representative selection and supplied-sequence checks,
local/short matches, reciprocal collapse and coordinate orientation, threshold
changes without a new search, cache integrity, source annotation preservation,
separate MMseqs2 membership/crosswalks, refusal to overwrite pipeline folders,
and no inheritance of old model predictions by new families. A real-MMseqs2
integration control searches two 400-aa proteins sharing a 100-aa domain and
checks that a low-coverage link survives; another runs real `mmseqs cluster`.
Browser checks verify single-pair edges are visible, source labels/identity
semantics are clear, and existing highlight controls work. No client protein collection or
historical Cytoscape session was run during implementation.
