# Figure key

The report contains Methods, Sequence clusters and Structure clusters. Each
interactive figure has a key; Methods is a paper-style narrative. Family
analysis is provided as a CSV download. Colors follow
the legend for the current view; the same hue in different tabs does not identify
the same group. Categorical palettes can reuse colors. Highlight rings and faded
items indicate a selection, not additional biological measurements.

| View | Each dot | Dot color | Dot size | Connector | Connector thickness | Position and orientation |
|---|---|---|---|---|---|---|
| Sequence clusters: Proteins | One original input protein | MCL family by default; optional functional group, putative product or screening category, as labeled in the color legend | Equal for all proteins | A retained direct pairwise sequence alignment | Higher amino-acid identity gives a thicker line | Schematic network layout with similarity springs. Axes and orientation are arbitrary; distances have no calibrated biological units. |
| Sequence clusters: Families | One MCL family | Screening/evidence category by default; optional functional group or putative product, as labeled in the color legend | More family members gives a larger dot, with logarithmic, capped scaling | Retained sequence alignments between members of the two families | More contributing protein pairs gives a thicker line; width does **not** encode mean identity | Schematic similarity network. Family proximity is not a phylogenetic distance or a coordinate on a protein. |
| Structure clusters | One distinct selected coordinate model; multiple input proteins may share it | Structural group by default; optional sequence family, structure source or mean pLDDT | More input proteins sharing the coordinate model gives a larger dot, with logarithmic, capped scaling | Links from the selected model to retained structural neighbors passing the TM-score/coverage thresholds | Constant width; greater opacity indicates a higher minimum of query- and target-normalized TM-score | UMAP within measured connected groups. Local proximity suggests fold similarity. Small groups use direct layouts. Disconnected islands are packed separately, so their relative distance and orientation have no quantitative biological meaning. |

Protein/family figures can retain only a subset of sequence edges for readability.
A missing connector is not evidence that the proteins are unrelated. MCL
membership can reflect indirect connections and is unchanged by display filters.

In the structural atlas, a **hollow dot** has no retained neighbor links. The
selection/hover ring identifies the active model. Proteins without eligible
coordinate models remain in the unmapped list rather than receiving invented
map coordinates. When colored by sequence family, a model shared by several
families is labeled **Multiple families**. Source colors are green for PDB,
blue for AlphaFold and orange for ESMFold. In the mean-pLDDT palette, blue is
at least 90, cyan is 70–89, yellow is 50–69, orange is below 50, and gray means
experimental or unavailable confidence. These are predictions of local model
confidence, not functional probabilities; experimental B-factors are not pLDDT.

The **3D model** shows a Cα backbone trace. Lines connect successive displayed
backbone positions; they are not a rendering of all atoms, bonds or bound hemes.
Its orientation is freely rotatable. The **sequence track** uses original query
amino-acid positions: blocks mark called domains and motif intervals. Query
features are projected onto homolog templates by sequence alignment; unmatched
or ambiguously mapped positions are identified in the feature information.
Default 3D colors show residue pLDDT for predicted models or the experimental
source color; domain/motif coloring can be selected independently of map colors.

The **Methods** tab describes the analysis, recorded thresholds and structural
coverage. Sequence family means MCL membership; structural group means Foldseek
membership of its model. Protein counts and unique coordinate-model counts are
different quantities. **Family results · CSV** contains one row per sequence
family, with saved measurements and available functional labels. Domain and
heme-motif tracks remain in the structural viewer. Original alignments, HMMs,
trees and domain files are retained without dedicated report tabs.
