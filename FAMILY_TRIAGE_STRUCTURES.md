# Focused EET-family screening and experimental PDB lookup

The scope of work calls for supported family annotation, public structure
retrieval and integration of sequence, structural and contextual evidence.
This update implements a focused **family review workflow** and experimental
structure lookup. It does not infer genomic neighborhoods or organism-level
EET capacity from an FAA, run Foldseek, or generate new structural predictions.
Those analyses need their own inputs and validation.

## What Cytoscape does

Cytoscape offers several layouts. Its edge-weighted spring-embedded and Prefuse
force-directed layouts arrange connected nodes using attraction/repulsion;
a numeric edge attribute can influence the layout. Such a network can be saved
and zoomed without making its coordinates an exact percentage-identity scale.
The meeting notes say Cytoscape was used and colors were entered manually; they
do not identify which layout or weighting parameters were used.

Primary documentation:
https://manual.cytoscape.org/en/stable/Navigation_and_Layout.html

The updated HTML uses a schematic similarity network, not MDS/PCoA or genome
AAI. Layout is initialized once from the exported links. Filters change visible
nodes and the camera without recalculating node positions. Initial spring
relaxation runs only for graphs of at most 10,000 nodes; positions can settle
briefly on opening. Above that size, component placement is static. Node dragging
is disabled; zoom/pan, hover, selection and searches remain available. Missing or capped links are
still explicitly reported; unrelated/disconnected components have no calibrated
inter-component distance.

## Update and generate focused reports without another search

After merging the PR:

```bash
cd ~/bin/eet_protein_clusters
git switch main
git pull --ff-only

EET_ROOT="$HOME/Marquette/eet/GramPosMHCsDedup"
EET_RUN="$EET_ROOT/DedupeGenes-families"

python protein_pipeline.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --output "$EET_RUN" \
  --refresh-reports
```

This uses saved annotation CSVs and existing model predictions. It makes no API
inference call or sequence search. If the full graph is still missing, use the
previously added `--rebuild-clustering-work` mode to recover it; see
[PROTEIN_WORKFLOW.md](PROTEIN_WORKFLOW.md). A sampled exported-network fallback
is labeled partial and never treated as the complete similarity graph.

The standalone helper remains supported with the actual existing summary filename:

```bash
python predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_predictions.csv" \
  --report-only
```

Default pipeline reports are `cluster_report.html` and
`cluster_report_sequences.html`. Standalone report filenames use the supplied
prediction CSV stem. Both now open on **All families**. The sequence view uses the faster balanced
overview at ≥35% identity, with complete available matches retained in CSV; see
[BALANCED_NETWORK.md](BALANCED_NETWORK.md). The
**Candidates & unresolved** view remains available from Candidate view.

## Simpler report controls and missing connections

The family view includes single-pair links. The sequence overview now balances
strongest-neighbor matches with a connectivity backbone rather than plotting
every redundant saved alignment.
**Candidate highlight** has four choices:

- All families.
- Heme + surface domain: at least one protein carries canonical heme motifs and
  a registered binding domain in the same sequence. In the sequence view, only
  proteins with their own combined evidence are highlighted.
- DNA/RNA or chaperone functions: the existing strong concordant alternative-
  function criterion, including DNA-binding functions; not an absolute claim
  that regulatory proteins cannot affect EET indirectly.
- Unresolved function: unknown or mixed-evidence families.

Selecting a candidate, function group, cluster, or search term **highlights**
matching dots and their incident lines. Other dots and qualifying overview lines remain
plotted as context and stay clickable. Selection does not move the camera or
recompute coordinates. Tables and the one **Download highlighted evidence CSV**
button list matching records; they do not limit which graph nodes are drawn.

**Function groups** is a checkbox dropdown, with OR selection among functions.
It also contains a Surface-domain evidence selector: detected, not detected,
or either. This is combined with selected functions by AND. Domain detection is
not a localization prediction or proof of surface exposure. A family-level
surface label can reflect one member; heme+surface candidate highlighting still
requires the same protein. Select all / Clear applies to function checkboxes;
Reset view also resets the surface facet.

Color and identity/support highlight thresholds are under collapsed **Display
options**. Identity/support thresholds reduce the actual lines drawn; biological evidence
selections continue to change highlighting only. Dot dragging is disabled; background panning and zoom remain available.
Complete similarity CSV files continue to be written beside the reports.

MCL membership is not an all-to-all identity requirement: A can match B and B
can match C without an A–C edge. The viewer never draws an alignment just because
two proteins share a cluster. Missing edges can also result from display cutoffs,
the HTML edge cap, an exported-preview fallback, or unavailable saved graph data.
A prominent notice now distinguishes these cases. The selected sequence shows
its displayed versus HTML-loaded direct-match counts and visible family size;
loaded counts are not a claim about alignments absent from a partial/capped file.

A selected protein remains accessible when highlight choices change, even if it
is outside the new highlighted set. No “Selection hidden by filters” message is
needed because context dots remain visible. Per-protein connection statistics are omitted from the selection panel.

Use the refresh command above to regenerate reports without searches. If the
notice says the full graph is missing, `--rebuild-clustering-work` restores saved
work or reruns only the protein-versus-protein search, as documented in
[PROTEIN_WORKFLOW.md](PROTEIN_WORKFLOW.md); it does not rerun NR or domain analysis.

## Systematic family decisions

| Decision | Initial view | Interpretation |
|---|---|---|
| EET candidate | Included | Same-protein heme+binding evidence or a supported EET/metal-reduction annotation; hypothesis, not confirmation |
| Unknown | Included | Unknown/DUF or general cytochrome family without a resolved specific role |
| Mixed review | Included | Conflicting functional evidence or incomplete support for an alternative function |
| Other annotated function | Separate review | Concordant ABC-transport product/domain evidence; retained for separate review, not declared biologically irrelevant |
| Alternative redox | Separate view | Nitrogen, DMSO/TMAO or sulfur-redox families; not automatically declared unrelated to EET |
| Supported unrelated function | Excluded from focused view | Strong concordant evidence for a different primary function under the direct EET-marker policy |
| Reviewer retain/exclude | As specified | Explicit, reasoned curation recorded separately from automatic evidence |

Automatic exclusion retains the earlier conservative policy: at least 80% of
**all members**, including unannotated proteins in the denominator, must have
concordant NR product **and** domain support for an exclusion-enabled category.
Known heme counts are required. Same-protein heme+registered binding domains and
cytochrome-family domains veto automatic exclusion. Default exclusion-enabled
categories cover DNA/RNA/translation/DNA-binding regulators and chaperones.
A generic ATPase, transport protein, DUF, short motif or isolated domain alone
is not sufficient to exclude a family. Concordant ABC-transport annotations are
placed in a separate known-function review group, rather than mislabeled unknown
or automatically excluded. Domain-only ABC calls remain in review, and
heme/surface/cytochrome evidence protects potentially relevant variants.

This is triage for candidate direct EET proteins, not a demonstration that an
excluded family cannot have an indirect/regulatory role in EET. No source
proteins, clusters, alignments or models are deleted. All families remain in
**All clusters** and in exported tables. Functional group colors, screening
colors and MCL cluster colors are separate choices. Model-generated gene/product
names and notes are preserved; screening does not overwrite them.

A name-collision safeguard now prevents `MtrA` alone from being an EET call:
MtrA can also be a DNA-binding response regulator. Named EET-family aliases
require redox/cytochrome context, or a relevant domain, rather than a bare gene
symbol. See NCBI's response-regulator record:
https://www.ncbi.nlm.nih.gov/gene/888743
and the existing MtrCAB reference in `cluster_report_rules.json`.

## Review files and manual curation

New siblings of each report are:

- `*_triage.csv`: one row per family, with decision, reason, evidence counts,
  inclusion in the focus set and whether the decision came from rules/reviewer.
- `*_focus_membership.tsv`: all proteins in focused families, retaining cluster IDs.
- `*_decisions_template.csv`: a template for explicit review.

Copy the template to a separate file such as `family_decisions.csv`; fill only
the families you want to curate, leaving other decisions blank:

```csv
cluster,decision,reason
cluster_000007,exclude,Concordant housekeeping family reviewed against domain architecture
cluster_000019,retain,Unresolved multiheme family retained for structural comparison
cluster_000026,review,Two incompatible architectures require family refinement
```

The only decisions are `retain`, `exclude` and `review`, each requiring a reason.
Then refresh:

```bash
python protein_pipeline.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --output "$EET_RUN" \
  --refresh-reports \
  --family-decisions "$EET_RUN/family_decisions.csv"
```

Manual decisions remain separate from gene/product prediction and retain the
original evidence, including any heme/surface combination you chose to exclude.
Their source file hash is saved. Thresholds, patterns and domain hints remain
configurable with `--report-rules`; these are visible local policies rather than
an unexplained confidence score. In API mode, malformed decision CSVs fail
before paid inference begins. Neither the LLM prompt nor response schema changes.

## Find experimental PDB structures from FAA proteins

`find_pdb_structures.py` is a separate optional tool using Python >=3.9's standard
library. No new software installation, paid API key or UniProt account is needed.
It sends the selected protein sequences to the public RCSB Search API and obtains
experimental structure metadata from the RCSB Data API.

For the header:

```text
GCA_014836905.1_ASM1483690v1MBD8037286.1
```

the extracted GenBank protein accession is **MBD8037286.1**. Assembly IDs are not
protein IDs. The extractor supports multi-digit ASM version numbers, versioned
GenBank/RefSeq protein accessions and explicit UniProt `sp|ID|`/`tr|ID|` headers.
An accession alone does not guarantee that a PDB structure exists, and GenBank
to PDB cross-references are not universal. The script therefore verifies matches
using the actual FAA sequence; it can also work when no accession is extractable.

Look up each protein (identical query sequences share cached requests):

```bash
python find_pdb_structures.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --membership "$EET_RUN/clustering/membership.tsv" \
  --output "$EET_RUN/pdb_structures" \
  --resume
```

Defaults are aligned identity >=0.9, query coverage >=0.7 and E-value <=1e-5,
with up to 20 returned candidate entities per unique sequence. A result cap is
reported, including when coverage filtering leaves no qualifying candidate.
`no_qualifying_match` means under these settings/returned candidates, not proof
that no structure anywhere in the PDB is related. Queries shorter than 25 residues
are explicitly not assessed. Unsupported query residue `J` is not silently changed.

For a small pilot, add `--max-proteins 10`. `--resume` reuses matching, checksum-
validated cached requests; changed query settings get distinct caches. HTTP
failures are reported as lookup errors, never as no structure. Requests are
rate-limited (default 1 request/second) and retried for transient errors. Large
collections can take substantial time; look up focused representatives first:

```bash
python find_pdb_structures.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --membership "$EET_RUN/clustering/membership.tsv" \
  --focus-families "$EET_RUN/cluster_report_triage.csv" \
  --representatives \
  --min-identity 0.3 \
  --min-query-coverage 0.7 \
  --output "$EET_RUN/pdb_templates" \
  --download \
  --resume
```

Here the purpose is broader **homolog-template discovery**, not claiming a
structure was solved for each query. The representative is the longest protein
per focused family, with lexical ID tie-break; other members are explicitly
`not_assessed` and never inherit its structural hit. Remove `--representatives`
and `--focus-families` to assess all supplied proteins. Repeated full-length
sequences share queries, while their original protein IDs/accessions remain
separate output rows.

### Structure results and interpretation

`structures.csv` retains every input protein, with explicit matched,
no-qualifying-match, not-assessed or error status, plus PDB/entity/chain IDs,
identity, query/target coverage, alignment coordinates, E-value/bit score,
experimental method, resolution where available and links. A protein may have
multiple structure rows. Match classes are:

- `identical_full_sequence`: the retrieved PDB entity's canonical polymer
  sequence equals the FAA sequence.
- `identical_aligned_region`: 100% identity in an aligned region, with different
  full sequences/lengths; not a full-protein identity claim.
- `homolog_template`: a similar sequence, not an experimental structure of the
  specific query protein.

`accession_confirmed` is a separate flag requiring the extracted accession to
be explicitly present in the retrieved entity's reference identifiers. Identical
sequence alone does not establish the structure's source organism. Coverage is
of the polymer sequence alignment, **not** modeled atomic-coordinate coverage;
unresolved residues and experimental construct changes still need inspection.
Predicted AlphaFold/other computed models are not mixed with experimental hits.

`--download` retrieves each matched PDB entry once as an mmCIF in `mmcif/`.
These are whole entries, which can include other proteins/ligands. Entity and
chain mappings must be used when choosing the relevant chain for Foldseek or
other structural comparisons; this tool does not silently perform that analysis.
Hashes, settings, retrieval time, successful cached requests, errors and download
hashes are recorded in `manifest.json`. `--force` refreshes remote requests;
`--resume` retains the saved snapshot. Changed/unverified cached coordinate files
are not silently accepted.

Primary API documentation:

- https://search.rcsb.org/
- https://data.rcsb.org/
- https://www.rcsb.org/docs/search-and-browse/advanced-search/sequence-similarity-search

### Add structure evidence back to the focused family report

```bash
python protein_pipeline.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --output "$EET_RUN" \
  --refresh-reports \
  --structures "$EET_RUN/pdb_structures/structures.csv"
```

The selection panel shows separately how many proteins were assessed, have
identical sequence matches, have partial/homolog templates or have lookup errors,
and links to the PDB. Unassessed proteins do not become negatives. Structural
hits do not automatically reassign function or promote an unknown family to EET.
Use the template output path instead if you ran the representative example.

## Validation

Synthetic/mocked tests cover screening decisions and guards, MtrA name ambiguity,
manual audit rules, focused exports, retained source data and model labels,
fixed coordinates across filters, accession extraction, exact/partial/homolog
structure classes, coverage rejection, nonexperimental exclusion, duplicate
sequence reuse, errors versus absence and report import without functional
transfer. Actual offline browser tests cover the focused defaults, navigation,
hover/selection, filters and downloads. Existing pipeline integration tests remain.

A live public control retrieved experimental crambin (UniProt P01542, PDB 1CRN)
as an identical full sequence with accession confirmation. Repeating with
`--resume` made zero network requests. No project protein collection was queried,
no paid model calls were made, and no biological accuracy benchmark or structural
prediction/Foldseek run is claimed.

## Compact report layout

The blue title bar now contains only a short view description and navigation.
Display options, network statistics/download links and connection help are
collapsed above the plot. Open **Network details** for available/displayed edge
counts, source limitations and the complete pairwise CSV. A missing/partial
similarity source is labeled in its summary even while collapsed.

The color legend is in a scrollable **Cluster colors** / **Color legend** panel
on the right. Click its heading to minimize or restore it; the selected-protein
panel expands into the free space. The selection panel no longer lists sequence
connection counts. Scientific definitions remain under the expandable methods.
These layout changes require only the usual report refresh.
