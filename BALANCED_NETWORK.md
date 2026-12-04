# Balanced protein similarity display

The previous uncapped view drew every saved alignment, including more than one
million lines for the 4,984-protein collection. The identity field only affected
emphasis. That was expensive to draw and visually obscured the proteins.

The new default sequence overview draws:

1. Saved matches with **at least 35% aligned amino-acid identity**.
2. Each protein's **five strongest available matches** at that cutoff.
3. A maximum-identity spanning forest: real links sufficient to preserve all
   connected components of the available graph at the cutoff.

All proteins, including isolates, remain. No alignments are invented and no
clusters, annotations, trees or HMMs are changed. The spanning forest keeps real
bridges that a simple global strongest-edge cap or nearest-neighbor-only display
could omit. Because it is built in descending identity order, connected components
are also preserved when the displayed identity cutoff is raised above the export
cutoff. This guarantee is for the available qualifying source graph, not unknown
alignments absent from a partial preview or the original search.

The overview has at most approximately `(neighbors + 1) * number_of_proteins`
lines (often fewer). At five neighbors, the 4,984-protein display therefore has
fewer than about 30,000 lines, rather than 1.1 million. The exact selected count
is reported in the regenerated HTML/manifest; the client collection was not run
during implementation.

## Update and regenerate existing reports

After merging the pull request:

```bash
conda activate eet-clusters
cd ~/bin/eet_protein_clusters
git switch main
git pull --ff-only

EET_ROOT="$HOME/Marquette/eet/GramPosMHCsDedup"
EET_RUN="$EET_ROOT/DedupeGenes-families"

python protein_pipeline.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --output "$EET_RUN" \
  --refresh-reports \
  --sequence-network balanced \
  --sequence-min-identity 35 \
  --sequence-neighbors 5
```

Open the regenerated `cluster_report_sequences.html`. This is a local report
refresh using saved matches. It does not repeat MCL, NR, domains, alignments,
HMMs, trees or LLM inference. No extra software installation is required.

The standalone `predict_cluster_annotations.py --report-only` helper supports
the same three sequence-display options.

## What the controls now do

- **Min. identity shown (%)** actually removes lower-identity lines from the
  drawing. It no longer merely dims them. It cannot be lowered below the cutoff
  used to export the overview; regenerate with a lower `--sequence-min-identity`
  if the source contains those matches.
- Candidate, function, surface-domain and cluster selections still **highlight**
  matching proteins without removing the other protein dots or changing their
  coordinates. Other qualifying overview lines remain context.
- Increasing a family-view minimum-pair-support setting also reduces the lines
  drawn. Family lines summarize retained protein-pair identities; they are not
  genome-wide AAI or ANI. Representative-search lines retain their separately
  labeled MMseqs2 identity metric.
- The expandable **Network details** section reports the reduced overview count
  and links to the complete
  available pairwise CSV. Missing lines in a sparse overview are a deliberate
  display choice, not proof that proteins are unalignable or have no identity.

The full `cluster_report_sequence_similarity.csv` retains **all available source
matches passing the report-generation source cutoff**, including redundant
matches omitted from the overview and matches below the default display cutoff.
It is streamed from the saved database instead of embedding its million records
in the HTML. A partial exported-preview source can only supply its surviving
matches and remains prominently labeled. Original search-stage thresholds still
apply; no absent comparison is inferred.

## Adjust the compromise

Use `--sequence-neighbors 3` for fewer connections or `10` for more, keeping the
backbone. Use `--sequence-min-identity 50` for a stricter exported graph. A
positive `--sequence-max-edges` adds an optional cap; balanced mode rejects a cap
smaller than its backbone rather than silently disconnecting the graph. A cap
above that minimum can reduce the extra nearest-neighbor connections.

To recreate the dense view of every available saved match explicitly:

```bash
python protein_pipeline.py \
  --input "$EET_ROOT/GramPosDedupeGenes.faa" \
  --output "$EET_RUN" \
  --refresh-reports \
  --sequence-network all \
  --sequence-min-identity 0 \
  --sequence-max-edges 0
```

This can again produce a large, slow HTML; the full CSV is available without
using that display. `--sequence-max-edges 0` means no **additional** cap beyond
the selected network mode, not a request to disable balanced selection.

Painting is coalesced to one animation frame during panning/zooming. Initial
force relaxation is disabled above 10,000 nodes or 50,000 loaded lines; this
changes animation cost, not the exported data. Smaller balanced graphs retain
the normal initial layout and fixed-position exploration.

## Validation

Tests verify real bridge preservation between dense groups, all isolates,
strongest-neighbor inclusion, deterministic ties, bounded display edge counts,
no invented edges, and equivalent connected components at every tested higher
identity cutoff. An additional cap cannot delete the backbone. Integration tests
check that the full CSV retains omitted and low-identity matches, report defaults
use 35%/five neighbors, all-edge mode is available, and source inputs remain intact.
Browser tests check that raising identity reduces actual painted lines while
all protein dots, evidence highlights, selection and CSV export remain available.
