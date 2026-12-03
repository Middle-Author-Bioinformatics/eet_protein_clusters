# Interactive family evidence report

`predict_cluster_annotations.py` now writes an offline HTML report beside its
four-column summary CSV. It also exports structured family evidence and
between-family protein-similarity edges. Python >=3.9's standard library is
sufficient; there is no added installation or API requirement for report refresh.

## Update and report on existing predictions, without another API request

After merging the PR:

```bash
cd /home/ark/MAB/bin/eet_protein_clusters
git switch main
git pull --ff-only

EET_RUN="$HOME/Marquette/eet/GramPosMHCsDedup/DedupeGenes-families"

python predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_predictions_llm.csv" \
  --clustering "$EET_RUN/clustering" \
  --report-only
```

**`--output` must name your existing prediction CSV.** Substitute its actual
filename if different. Report-only reads that file, leaves it and its API work
folder untouched, and regenerates HTML/evidence outputs. It needs no key. It
also accepts a plain prediction CSV without the API work folder. Partial saved
predictions produce a report of the matching clusters actually present.

For the larger collection, set:

```bash
EET_RUN="$HOME/Marquette/eet/GramPosMHCs/GramPosMHCs-families"
```

If needed, generate the per-protein input CSVs first from completed pipeline
results (no sequence searches or API calls):

```bash
python export_cluster_csvs.py --pipeline "$EET_RUN" --force
```

New inference runs generate the same report automatically:

```bash
python predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_predictions_llm.csv" \
  --clustering "$EET_RUN/clustering" \
  --resume
```

`--resume` uses accepted matching API responses. **The inference prompt and JSON
schema have not changed in this report addition**: no inference rerun is needed
just to produce HTML. `--force` still requests new, billable model inference;
do not use it for report refresh. `--local-only` still means deterministic
counted labels, not model reasoning. Neither report rules nor functional colors
overwrite the model's gene, product or notes.

## What information is sufficient?

| Evidence | Saved source | Use |
|---|---|---|
| Predicted gene, product, free-form notes | Existing summary CSV | Labels and bottom notes section |
| NR products, domains, canonical motif counts | Per-protein cluster CSVs | Exact feature counts and rule support |
| Protein-pair amino-acid identity and coverage | `clustering/work/proteins.sqlite` | Protein-similarity network aggregated to MCL families |
| Genome ANI | Not present in this protein workflow | Cannot be inferred from these files |
| Localization, genomic neighborhoods, structures, query taxonomy | Not present in these CSVs | Not inferred by this report |

ANI is nucleotide identity between genomes. Here the network uses **retained
pairwise amino-acid identities**, and does not claim ANI or genome-wide AAI.
The meeting agenda's Cytoscape view similarly depicts protein relationships and
manually assigned functional colors; this report replaces manual coloring with
visible, configurable functional rules.

The default clustering folder is auto-detected as `INPUT.parent/clustering`
when its saved database exists. An explicit `--clustering` with a missing or
incompatible database fails instead of silently drawing false relationships.
Without any database, the report still provides the annotation inventory and
table, but clearly labels the arrangement as **not sequence similarity**.

## Network definition and limitations

One dot represents one unchanged MCL family; no families are reclustered.
Dot size grows logarithmically with protein count. Dot colors default to the
functional categories described below, with a second coloring option for exact
model-predicted products.

Each edge aggregates **all retained between-member protein pairs** joining two
families in the original MCL input graph, not a sampled HTML network. Each pair
has the HSP selected by the original clustering weight/bit-score rule. An edge
records its pair count, unweighted mean/min/max identity, distinct carriers in
each family, their fractions, and minimum bilateral coverage. Reversed protein
and cluster order is handled explicitly. Self/intrafamily edges do not become
between-family links. No-hit families and singletons remain as isolated dots.

`--report-min-identity` (default 35%) first filters individual saved protein pairs
before aggregation. The browser identity control then filters aggregate edges
by the **precomputed mean**, not by re-running pair selection. The original
DIAMOND E-value, identity, coverage and hit-reporting limits still apply; this
cannot recover relationships omitted by those limits. Missing links are not
proof that families are unrelated. A complete representative-sequence comparison
would require a separate search and is not silently substituted here.

Line width increases with pair count on a logarithmic scale. At least **two**
pairs are required in the initial display; set the support control to 1 to see
all saved links. Mean identity influences the spring layout. Components and
isolate positions are schematic; axes, distances and draggable positions have
no calibrated biological interpretation. Function colors never determine the
layout. All selected clusters are embedded without protein-level sampling.

## Structured evidence instead of cryptic notes

Hover over a dot or click a table row. The compact hover and persistent panel show:

- **Surface-domain: Yes/No**, with carrier count. This means a detected match in
  the configured *binding* registry, not experimentally determined localization.
  No means no registry match, not absence of every possible surface feature.
- **Heme-protein: Yes/No** by the canonical CXXCH screen, with carrier count.
  Legacy CSVs missing motif counts show **Unavailable**, never invented zeroes.
- **# hemes: motif estimate**: median and minimum–maximum canonical CXXCH count
  per protein, including zero-count members. This is not measured heme occupancy
  or a count of alternative heme motifs.
- **Heme + surface, same protein**, counted from the same row. Evidence split
  across two family members is not treated as a combination.
- G5/adhesive-context and sortase-machinery counts as separate fields. Sortase
  is not counted as a surface-binding domain in a potential substrate.
- Prevalent domains, with counts and percentages, followed by free-form model
  notes at the bottom. The persistent panel also lists all detected domains,
  observed NR product frequencies and category-support counts.

Prevalence defaults to presence in at least 50% of all proteins in a family;
repeated copies count once per protein. All feature fields are calculated from
protein rows, independently of the model's notes.

## Systematic functional colors and candidate screening

The report has two independent annotation layers:

1. **Gene/product names:** the accepted model inference, retained verbatim.
2. **Functional group and screening disposition:** transparent local rules over
   observed per-protein NR products and named domains, never guesses extracted
   from the model's free-form notes.

The default functional categories are EET/metal-reduction annotations;
nitrate/nitrite/hydroxylamine redox; DMSO/TMAO redox; sulfur redox;
DNA/RNA/translation; protein folding/chaperones; and generic cytochrome/heme
families. EET-related names are leads, not confirmed functions. Unknown/DUF-only
families remain unresolved. Conflicting categories are tracked; generic
cytochrome evidence may coexist with a more specific redox family.

A functional group requires **at least 80% of all proteins** to have one
nonconflicting category from product or domain evidence. All members are in
the denominator, including no-hit/hypothetical records. Families without a
qualifying group remain mixed or unresolved.

Only the default **DNA/RNA/translation** and **protein-folding/chaperone** groups
can be deprioritized from the direct EET-marker view, and only if:

- at least 80% of all proteins have matching NR product **and** supporting domain
  evidence for that group within the same protein;
- motif counts are available;
- no member has both a registered binding domain and a positive heme-motif count;
- no detected domain matches the cytochrome-family guard.

Same-protein heme+binding evidence prevents exclusion and is highlighted.
Alternative respiratory redox families stay in a separate review category;
nitrite reductase is not automatically declared irrelevant to EET. Motifs alone
cannot promote every housekeeping protein to an EET candidate. This is a
conservative screening policy, not a validated classifier of biological
noninvolvement, and it does not remove proteins from any input or output family.
Use **Hide deprioritized alternatives** to focus the view; the excluded-from-view
families remain available under **Deprioritized alternatives only** and in CSVs.

The original scope additionally includes structural comparisons, genomic context
and organism prioritization. This report supports sequence-family triage; it
cannot supply those missing analyses or rank organism-level EET capability.

## Customize the policy

Copy `cluster_report_rules.json`, edit its regex patterns, category colors,
fraction thresholds, deprioritization flags or additional surface models, then:

```bash
python predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_predictions_llm.csv" \
  --clustering "$EET_RUN/clustering" \
  --report-rules /path/to/my_report_rules.json \
  --report-only
```

An additional surface model entry looks like:

```json
"cd12345": {
  "name": "Your verified binding model",
  "category": "binding",
  "aliases": ["exact_reported_model_name"]
}
```

Categories are `binding`, `context` or `machinery`. This example is a placeholder,
not a verified CDD accession. Native CDD accessions and exact model names are
preserved. The built-in binding registry covers SLH, Choline_bind_1/CW_binding_1,
CW_binding_2 and LysM; G5 is context and Sortase is machinery. See
[CSV_CLUSTER_PREDICTIONS.md](CSV_CLUSTER_PREDICTIONS.md) for the six accession
interpretations. Registry coverage is limited and customizable.

## Files and audit trail

For `cluster_predictions_llm.csv`, new siblings are:

- `cluster_predictions_llm.html`: self-contained searchable report; works offline.
- `cluster_predictions_llm_evidence.csv`: structured metrics and screening reasons.
- `cluster_predictions_llm_similarity.csv`: complete aggregate edge table, including
  edges hidden by the initial two-pair browser filter.
- `cluster_predictions_llm_report_manifest.json`: rule contents/hash, original
  clustering parameters/software where present, saved graph hash, source and
  prediction hashes, report implementation hashes, output hashes and zero report
  API requests. Hashing a large saved graph can take time but does not search NR.

Browser CSV downloads export the current visible subset. All families remain in
the sibling evidence file. Existing source CSVs and the four-column prediction
CSV keep their format. Report-only does not alter API cache validity; changing
only report rules cannot cause another model inference.

## Validation and biological scope

Tests cover same-protein vs split evidence; repeated domains; G5/sortase
separation; missing counts; all-member denominators; conflicting groups;
concordant and vetoed deprioritization; unknown/alternative-redox retention;
custom rules; canonical endpoint orientation; mean identity and carrier support;
isolates; stale/mismatched mappings; preservation of model values and API cache;
keyless report refresh; safe embedding; and offline browser hover, filtering,
table selection, coloring and CSV downloads. API responses are mocked. No live
API requests, new database searches or biological accuracy benchmark are part of
these tests.

The default rules are deliberately small, auditable heuristics. Biological
background sources are listed inside the rules/report, including NCBI CDD's
DnaJ, DEXDc and NrfA descriptions, MtrCAB primary research, and InterPro entries.
These support family interpretations, not measured sensitivity/specificity of
the screening policy.

## Sequence view: one dot per protein, colored by MCL cluster

Report generation now writes a second, linked view:
`OUTPUT_STEM_sequences.html`. All sequences from the selected prediction
clusters are embedded, including every singleton and every sequence without
an exported edge. There is no node sampling or collapse to family dots.

The default color is **MCL cluster**; color can also be switched to functional
group or predicted cluster product. A cluster dropdown focuses the view without
changing memberships. Sequence hover/click details show the protein's own NR
product, NR hit organism, domain list and canonical motif count. Cluster-level
model predictions, notes and screening disposition are labeled separately;
positive family-level features are never copied onto an individual protein.

Sequence edges are the exact retained DIAMOND protein-pair alignments, including
both within-family and between-family pairs, not the family-average edges.
Their width increases with amino-acid identity. The browser identity filter
applies to individual pairs. Positions remain schematic. For more than 10,000
visible sequences, iterative force relaxation is disabled for responsiveness;
connected-component placement, zoom, pan, search and cluster selection
remain available. The table displays 200 rows per page, with every filtered row
included in CSV downloads.

The default now embeds **every saved edge**, opens on All families, and applies
no extra browser identity or minimum-support cutoff. The family view includes
single-pair links. Thus no recorded line is hidden merely by a default display
setting. Candidate and function controls highlight matches without hiding context.
A surface-domain detected/not-detected facet is available inside Function groups.
The table and CSV export list highlighted matches; every loaded graph dot and
line remains plotted, including when highlight identity/support thresholds change.
An explicit positive `--sequence-max-edges` can cap the strongest links; `0`
requests the uncapped default:

```bash
--sequence-max-edges 0
```

A complete viewer of saved links is not an exhaustive alignment of every possible
protein pair. Original search-stage thresholds still determine which comparisons
exist, and a partial exported-preview source cannot recover deleted alignments.
These limitations remain prominently labeled. Refresh existing HTML to apply the
new defaults; no NR, domain or LLM rerun is required.

Larger edge sets/files may take longer to generate and display. Neither option
reruns a search. The additional sibling CSVs are `OUTPUT_STEM_sequence_evidence.csv`
(all proteins) and `OUTPUT_STEM_sequence_similarity.csv` (the exported edges,
subject to the stated limit). The report manifest records node counts, complete
and exported edge counts, selection policy and hashes for both views.

### Correct command for an existing `cluster_predictions.csv`

If your saved summary is named `cluster_predictions.csv`, use that actual name,
rather than the example `cluster_predictions_llm.csv`. Set the run directory
again in the current terminal:

```bash
EET_RUN="$HOME/Marquette/eet/GramPosMHCsDedup/DedupeGenes-families"

python ~/bin/eet_protein_clusters/predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_predictions.csv" \
  --report-only
```

The saved similarity graph is auto-detected at
`$EET_RUN/clustering/work/proteins.sqlite`. If absent, the two reports still
provide evidence tables/inventory dots, and clearly label similarity as
unavailable. No edges are invented from annotations or membership.

An explicit `--clustering` now accepts the pipeline root, clustering folder,
work folder or exact database file. Incorrect explicit paths still fail with
the full resolved path; a different run is never silently substituted.
If the missing-graph error persists after correcting `EET_RUN`, check:

```bash
printf 'Run directory: %s\n' "$EET_RUN"
ls -lh "$EET_RUN/clustering/work/proteins.sqlite"
```

An existing `clustering/` directory alone does not establish that its `work/`
database is present/readable. Do not rerun the full pipeline just to diagnose
this: the check above distinguishes the expected file from its parent directory.
Report-only requires no API key and does not modify the saved inference CSV or
API caches. The inference prompt and model schema remain unchanged.

### When `clustering/work/` is absent but network exports remain

Some retained result folders contain the final `clusters/`, `membership.tsv`,
`protein_network_nodes.tsv` and `protein_network_edges.tsv`, but no working
SQLite database. The earlier report required that internal database and failed
with the reported error; the clustering results themselves can still be intact.
A directory listing cannot establish why working files are no longer present.

The updated report automatically reuses these three exported TSVs if the full
SQLite graph is unavailable. It validates memberships, node IDs, edge endpoints,
identities and coverage, then reads them through a temporary in-memory index.
It does not recreate or write a database in the run folder, rerun a search, or
alter source tables. The same corrected `--report-only` command above applies.

**These TSVs are earlier network previews, potentially sampled** (the older
network's defaults were 1,000 displayed nodes and 5,000 edges). The fallback
therefore always labels its source as an **exported preview**, never a recovered
complete graph. Both reports display a partial-network notice and record source
hashes and preview counts in the manifest. Every protein from the input CSVs
still has a dot and its own evidence, including proteins outside that preview;
only explicitly saved links are shown. Unexported alignments cannot be recovered
from annotations or membership, and missing lines must not be interpreted as
absence of sequence similarity.
