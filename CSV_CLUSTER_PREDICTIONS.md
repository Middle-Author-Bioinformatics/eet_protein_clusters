# Model-reasoned cluster annotations from saved CSVs

`predict_cluster_annotations.py` reads per-protein cluster CSVs and writes:

```csv
cluster,predicted_gene,predicted_product,notes
```

**Default API mode uses the model's inference.** Python supplies observed
frequencies and validates response format; it does not replace the model's gene,
product or notes with hardcoded votes. Protein sequences, searches, alignments,
HMMs and trees are not submitted or rerun.

## How the prompt changed

The initial prompt asked for cautious family synthesis and often produced
unwanted editorial notes. PR #17 then went too far: its prompt said to exactly
copy `label_summary.annotation`, and Python overwrote the model result with
counted labels and preset notes. That was deterministic counting, not a fresh
model interpretation.

The current API prompt instead asks the model to:

- Start with the most common assigned product and gene labels, then reason about
  synonymous descriptions, spelling variants, generic labels, ties and conflicts.
- Preserve a clear prevailing annotation rather than replacing it with an
  unnecessarily broad family label. The code does not select the API answer or
  resolve ties alphabetically.
- Use supplied gene symbols when available. If absent, infer a conventional gene
  from the dominant product/domain evidence when the mapping is clear, or use
  `unknown` when ambiguous. An inferred symbol should be noted briefly.
- Look for heme motifs plus surface-associated domains in the same protein row.
  Examine all supplied domain annotations, including those outside the small
  registry used to generate hints. Keep G5 context and sortase machinery separate
  from substrate binding domains.
- Write only short, concrete notes, such as `heme+SLH: 7/30 proteins`, `two product
  groups`, or `gene inferred from dominant product`. Notes may be empty. Avoid
  stock caveats, explanatory prose, recommendations and the rejected
  `This supports ... but not ...` wording.

The full prompt is `SYSTEM_PROMPT` near the top of the script. These are model
instructions, not hardcoded label/notes substitutions. Style compliance and
biological accuracy are not guaranteed by JSON Schema.

## Update after merging this PR

```bash
cd /home/ark/MAB/bin/eet_protein_clusters
git switch main
git pull --ff-only
```

Python >=3.9's standard library is sufficient. Keep the repository modules
alongside the helper; it imports the existing API transport and evidence
utilities. No SDK or additional software installation is required.

Every run also writes an interactive HTML family evidence report and structured
evidence/edge CSVs. For a saved prediction CSV, `--report-only` generates these
without calling the API or changing gene/product predictions. Supply
`--clustering "$EET_RUN/clustering"` for the protein-similarity layout.
See [CLUSTER_EVIDENCE_REPORT.md](CLUSTER_EVIDENCE_REPORT.md) for exact commands,
structured hover fields and configurable functional screening rules.
This report addition does not change the inference prompt or JSON schema.

## Fresh API inference for your existing CSVs

Use your actual run directory. For the deduplicated collection:

```bash
EET_RUN="$HOME/Marquette/eet/GramPosMHCsDedup/DedupeGenes-families"
```

For the larger collection, use this instead:

```bash
EET_RUN="$HOME/Marquette/eet/GramPosMHCs/GramPosMHCs-families"
```

If your CSVs already have motif counts, no re-export is needed. Otherwise refresh
saved annotations and canonical CXXCH counts locally:

```bash
python export_cluster_csvs.py --pipeline "$EET_RUN" --force
```

For separately generated MCL/NR/Pfam or CDD results, see [CSV_EXPORT.md](CSV_EXPORT.md).
The exporter counts motifs from saved protein FASTAs and makes no API calls.

Set the key if it is not already exported in this terminal. Run the first line,
paste the key at its prompt, press Enter, then run the export/echo lines:

```bash
read -rsp 'OpenAI API key: ' OPENAI_API_KEY
export OPENAI_API_KEY
echo
```

Alternatively set `API_KEY` in your local copy of this helper. Environment
variables take precedence. Keys are excluded from saved request bodies,
responses, manifests and CSVs; they are sent only in the HTTPS authorization
header.

For a **fresh model inference**, with a separate output preserving old summaries:

```bash
python predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_predictions_llm.csv" \
  --force
```

**Do not add `--local-only`.** `--force` ignores response caches and makes new
billable requests, one per selected cluster. The output contains the model's
accepted gene, product and notes, not a deterministic replacement.

For a small paid pilot, add `--max-clusters 10`. Afterward, remove that limit and
replace `--force` with `--resume` to keep the completed pilot responses and
process the rest. If interrupted, use `--resume` rather than repeating `--force`
so completed paid requests are not unnecessarily repeated.

A no-cost prompt preview uses `--dry-run --max-clusters 5`. Preview requests are
never treated as completed predictions. The changed prompt and evidence payload
invalidate earlier forced-vote API caches even under `--resume`; `--force` is
provided above to request a fresh run explicitly.

## Inputs and evidence

Required CSV columns are `protein_id,top_nr_product,top_nr_taxon,domains`.
`heme_motif_count` should contain nonnegative integer counts of canonical,
non-overlapping CXXCH matches. Legacy CSVs without counts are marked unavailable,
not assigned zero. NR taxon is the hit organism in its title, not query taxonomy.
Domain lists contain names/accessions separated by `|` and retain native CDD IDs.

Optional `top_nr_gene`, `assigned_gene`, `gene_name` or `gene` columns, or explicit
`gene=xxx` product tags, provide observed gene symbols. Default exported CSVs
have no gene-symbol column: in API mode the model can reason about a conventional
symbol using the product/domain evidence. This differs from local-only voting,
which has no gene-inference ability. Conflicting supplied gene fields are errors.

Every selected row is retained, including no-hit proteins. The API payload
contains exact observed label frequencies, domain counts per protein and
non-exhaustive same-protein surface hints. It contains **no preselected gene,
product, alphabetical tie choice or prewritten notes**. The raw rows remain
available for the model to reason across evidence and detect combinations that
are not in the hint registry.

Complete API evidence defaults to a 200,000-character limit per cluster. Larger
payloads fail before API calls and do not silently drop or sample proteins.
Increasing `--max-evidence-chars` also requires keeping within the chosen model's
context limits. `--max-clusters N` selects only the first N sorted cluster files.

## Surface hints

Heme/surface hints require a positive motif count and the domain in the same
protein row; features split between different proteins do not qualify. Repeated
copies count once per protein.

| Pfam reference | Hint category |
|---|---|
| PF00395 SLH | Binding-associated domain |
| PF01473 Choline_bind_1 / older CW_binding_1 | Binding-associated repeat |
| PF04122 CW_binding_2 | Binding-associated domain |
| PF01476 LysM | Peptidoglycan-binding-associated domain |
| PF07501 G5 | Broader extracellular/adhesive context |
| PF04203 Sortase | Anchoring machinery, not a substrate binding domain |

The registry in `cluster_annotation_votes.py` supports Pfam versions, CDD
`pfamNNNNN` IDs and exact known model-name aliases. It preserves reported CDD
labels. Registry metadata was checked against the six InterPro/Pfam API entries
on 2026-12-02. This is a hint list, not the boundary of the model's analysis.
The model is instructed to treat domain/motif annotations as evidence, rather
than measurements of surface exposure, heme occupancy or EET activity.

## Optional local-only utility

```bash
python predict_cluster_annotations.py \
  --input "$EET_RUN/cluster_csvs" \
  --output "$EET_RUN/cluster_counts.csv" \
  --local-only --resume
```

This mode performs no inference or API calls. It retains deterministic voting,
alphabetical tie breaks, and curated registry flags as a separate utility. It
is not equivalent to a model-reasoned summary and must not be used when fresh
LLM interpretation is wanted. It does not use the API payload-size cap.

## Outputs and provenance

For output `cluster_predictions_llm.csv`, the sidecar folder is
`cluster_predictions_llm_work/`. It contains evidence, exact request bodies,
raw responses, validated cache stamps and `manifest.json`. The manifest records
`annotation_method: model_reasoning` for API mode versus `observed_label_vote`
for local-only mode, and per-cluster `api`, `cached_api`, `local_vote`, `dry_run`
or `api_error` status. `api_requests` counts newly attempted cluster calls in
that invocation. New model calls may each have transport retries.

JSON Schema fixes output keys and types. Python checks lengths, single-line
format and a single gene symbol, and trims surrounding whitespace. **It does not
change accepted API gene/product/notes values based on local votes or replace
model notes.** Raw output remains available for inspection. Product labels are
limited to 180 characters and notes to 600; empty notes are valid.

Resume requires matching CSV bytes, prompt/model/settings and response hashes.
Input manifests select and hash-check only generated CSVs. Duplicate IDs,
negative/noninteger counts, malformed inputs and changed exports fail before
paid requests. Put summary output outside the CSV input folder.

Transient failures use existing retry/backoff handling. Bad credentials, model
access or exhausted quota stop the run. Other incomplete, refused or invalid
responses produce explicit error rows without accepted predictions and exit
status 2. Fatal failures can leave a partial table, with the failure recorded in
the manifest. No old local result is silently substituted for a failed inference.

API requests submit CSV metadata, not amino-acid sequences, and use
`store: false`. That flag alone does not promise zero retention. The protein
pipeline never calls this optional helper automatically.

Official API references used for the existing transport:

- https://developers.openai.com/api/docs/guides/structured-outputs?api-mode=responses
- https://developers.openai.com/api/reference/resources/responses/methods/create
- https://developers.openai.com/api/docs/models/gpt-5.4-mini

Tests use mocked model responses and synthetic CSV/FASTA fixtures; no paid
requests or live biological-accuracy benchmark were run. Regression tests verify
that API inference can differ from the local vote, inferred genes survive when
no explicit gene column exists, empty notes are accepted, no selected answers
enter API payloads, model notes survive unchanged, cached accepted responses
remain intact, and local-only counting remains isolated from API mode.

The report also includes `OUTPUT_STEM_sequences.html`: one dot per sequence,
colored by MCL cluster, linked from the family overview. It preserves all
sequence nodes, supplies protein-specific evidence and a cluster selector, and
bounds only the displayed edges (50,000 strongest by default;
`--sequence-max-edges 0` includes all). See the sequence-view section of
[CLUSTER_EVIDENCE_REPORT.md](CLUSTER_EVIDENCE_REPORT.md), including the corrected
report-only command for an existing `cluster_predictions.csv`.
