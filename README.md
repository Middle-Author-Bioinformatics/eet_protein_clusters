# Protein families, structures and one interactive report

One protein FASTA → sequence clusters, NR/domain annotations, alignments, family HMMs and trees → PDB/AlphaFold retrieval → optional ESMFold predictions → structural clustering and an atlas-style map.

Open **`OUTPUT/index.html`** to navigate the linked sequence, family, domain, structure and family-profile views. Selecting a protein follows its original ID between analyses. The original standalone scripts and their output files remain available.

## Install

```bash
git clone https://github.com/Middle-Author-Bioinformatics/eet_protein_clusters.git
cd eet_protein_clusters
conda env create -f environment.yml
conda activate eet-clusters
```

To update an existing `eet-clusters` environment, use `conda env update -n eet-clusters -f environment.yml`.

Core dependencies are Python 3.11, DIAMOND, MCL/mcxload, MAFFT, FastTree, PyHMMER, Biopython, NetworkX, Matplotlib, Requests, NumPy, SciPy, UMAP and Foldseek. They are listed in `environment.yml`. `requirements.txt` installs the Python packages only; external executables still need installation.

Provide an existing **NR DIAMOND database** and **Pfam-A HMM database**. They are not bundled or downloaded automatically. A local copy of the full AlphaFold/PDB databases is unnecessary. Pfam/custom models must have gathering cutoffs; the advanced standalone profiler also supports explicit E-value fallbacks.

For CDD instead of Pfam, install `conda install -n eet-clusters -c conda-forge -c bioconda blast rpsbproc` and use `--cdd /path/to/prepared_CDD` instead of `--hmm`. See [CDD.md](CDD.md) for preparing a checked CDD snapshot.

## Run

```bash
python eet_pipeline.py \
  -i proteins.faa \
  --nr-db /path/to/nr.dmnd \
  --hmm /path/to/Pfam-A.hmm \
  -o results -t 32
```

FASTA IDs are the first whitespace-delimited token and must be globally unique. `.faa.gz` input is supported. Sequences are uppercased and terminal translation stops removed; invalid residues, internal stops and duplicate IDs fail visibly. Original IDs and descriptions are retained.

The default run retrieves existing structures and produces the report without starting de novo inference. To relax structure retrieval to 90% identity and coverage, add:

```bash
--structure-identity 90 --structure-coverage 90
```

These thresholds filter both the NR candidates and the downloaded coordinate chain against the original query. Functional NR annotation uses the broader NR search independently of the stricter structure-selection cutoff.

### Main controls

| Argument | Default | Purpose |
|---|---:|---|
| `-t, --threads` | 8 | CPU threads |
| `--inflation` | 2.0 | MCL sequence-family granularity |
| `--structure-identity` | 95 | Minimum identity percentage for NR candidates and validated coordinate chains |
| `--structure-coverage` | 95 | Minimum percentage coverage on both proteins/chains during retrieval |
| `--tm-score` | 0.5 | Structural clustering and map cutoff; structural alignment coverage is 80% |
| `--predict-missing` | off | Run/resume ESMFold for unresolved sequences |
| `--esmfold-env` | active Python | Existing ESMFold Conda environment name or path |
| `--device` | cpu | ESMFold device: `cpu` or `cuda` |
| `--tmpdir` | tool default | DIAMOND scratch directory on a filesystem with enough space |
| `--cluster-predictions` | none | Optional existing family-label CSV; no LLM requests are made automatically |

### Optional de novo prediction

Keep ESMFold in its own working **fair-esm/OpenFold environment**. The core environment does not install those dependencies, which have separate PyTorch/OpenFold requirements. For a fresh installation, follow the [upstream ESMFold v1 instructions](https://github.com/Biohub/esm-archive#esmfold). An existing installation can be checked with:

```bash
conda run -n esmfold python -c 'import torch, esm; print(torch.__version__); print(hasattr(esm.pretrained, "esmfold_v1"))'
```

Then add prediction to the same command:

```bash
python eet_pipeline.py -i proteins.faa --nr-db /path/to/nr.dmnd \
  --hmm /path/to/Pfam-A.hmm -o results -t 32 \
  --predict-missing --esmfold-env esmfold --device cpu
```

ESMFold runs one distinct unresolved sequence at a time, reusing completed, sequence-verified models. It does not remodel proteins already represented by a homolog template. Exact, homolog/partial-template and query-prediction provenance remains explicit. Ambiguous/nonstandard sequences are recorded and skipped rather than silently substituted. Per-model failures remain in the results; successful predictions are retained.

CPU prediction can take substantial time for thousands of proteins. Benchmark the installed predictor before committing the server; the standalone [structure follow-up instructions](README2.md) include a ten-sequence pilot. Use `--device cuda` only in a working GPU environment. Prediction needs no MSA database.

## What happens

1. **Sequence families:** the original DIAMOND all-versus-all search and MCL workflow, using 35% identity, 50% coverage on both proteins and inflation 2 by default. Singletons are retained.
2. **Annotations and family products:** one broad NR search (up to 100 reported targets per query), Pfam or CDD evidence, per-family CSVs/domain tables, MAFFT alignments, audited HMM curation and FastTree trees. Tiny or uninformative families retain explicit unresolved statuses.
3. **Structure retrieval:** reuse that NR search, including subject aliases. Examine ranked hits until an acceptable PDB/AlphaFold chain is found; validate its actual coordinate sequence against the original query. Lookups are online and cached. The local FASTA is not submitted to a remote folding service.
4. **Optional predictions:** ESMFold fills unresolved sequences locally. Identical sequences are predicted once and mapped back to every input ID.
5. **Structural analysis:** compare selected protein chains with Foldseek TM-align; cluster at TM-score >0.5 and 80% coverage on both coordinate chains. Groups are representative-based, not an all-pairs guarantee. Experimental B-factors are never used as pLDDT.
6. **Combined report:** sequence/family networks, domain evidence, profile tables and the structural atlas are embedded together. Protein selection links the views. UMAP uses measured structural neighborhoods; disconnected islands are arranged for navigation and have no calibrated between-island distances.

Atlas links use the smaller of query- and target-normalized TM-scores. Their neighbor graph can therefore differ from the representative-based cluster partition; colors and map islands are distinct results.

The atlas uses coordinate-based similarities. The Biohub ESM Atlas instead uses learned ESMC features; this package provides a similar interaction style and does not invent SAE feature activations.

## Results overview

### Combine results you already have

If the sequence analysis and structure follow-up were run separately, assemble the
same consolidated interface directly from those saved folders:

```bash
python consolidated_report.py \
  --sequence-results DedupeGenes-families \
  --structure-analysis structure_analysis \
  -o combined_report
```

Open `combined_report/index.html`. This command reads the completed structural
atlas, verifies protein IDs, family assignments and model checksums, and retains
its measured scores and map positions. It runs no DIAMOND/NR search, domain
annotation, Foldseek search, UMAP layout, MAFFT family alignment or prediction. The original
result files are unchanged. Relative directory links provide downloads; keep
the source folders available for full coordinate/alignment/HMM downloads.
The HTML itself can be copied alone for interactive browsing. Rerun the command
to refresh a report built from the same source folders.

The structure viewer has an **Expand model** button and a model-height slider.
The sequence track shows domains at their saved query coordinates and putative
heme-related patterns, including CXXCH and the existing extended motif rules.
The original heme-motif count is canonical CXXCH; the track also labels extended
and heme-b-associated patterns separately.
Click a track feature or its label to highlight mapped residues in 3D, or color
the model by domains or motifs. Motifs do not demonstrate actual heme binding.

Domain positions are read from `domains/domain_hits.tsv` or saved protein
architectures, using selected calls when selection flags exist. If the table is
elsewhere, add `--domains /path/domain_hits.tsv` (or an architecture table/folder).
The retrieval FASTA is found through the preparation manifest; use
`--fasta proteins.faa` if it has moved. Missing positions/sequences are labeled
as unavailable. Domain names alone are not converted into invented boundaries.

Positions are **1-based on the original query sequence**. For a homolog template,
global sequence alignment projects those positions onto ordered coordinate
residues, preserving author residue numbers/insertion codes for reference.
The viewer reports residues missing from coordinates and template substitutions.
Ambiguous gap placements disable 3D projection while retaining the sequence
track. A motif in the query is not silently substituted by a motif in its template.

To update only an existing standalone atlas viewer, with the same saved map:

```bash
python structure_atlas.py -i structure_analysis --refresh \
  --sequence-results DedupeGenes-families
```

Legacy sequence results without HMM/tree completion fields display these counts
as **Not recorded**. Settings absent from imported manifests are also labeled
as unrecorded rather than assigned defaults. Available saved views remain usable.

The Overview tab reports input proteins, sequence families, structural groups, unique coordinate models, retrieved exact/homolog matches, ESMFold predictions, missing coordinates, HMMs and inferred trees. Every protein remains in the searchable table, including failures and records without structures. One atlas point can represent several input proteins sharing the same coordinate model.

| Output | Contents |
|---|---|
| `index.html` | Single consolidated interactive report; no web server required |
| `protein_results.tsv` | One row per original protein with annotations, sequence family, structural group, source and match/confidence metrics |
| `cluster_crosswalk.tsv` | Counts linking sequence families to structural groups; missing structures retain a blank structural group |
| `summary.json` | Brief machine-readable results overview |
| `sequence/` | Original clustering, NR/domain results, cluster CSVs, family alignments/HMMs/trees and legacy reports |
| `structures/` | Retrieval audit, selected full coordinate files, caches and unresolved FASTA |
| `structure_analysis/` | Selected chains, prediction queue/models, Foldseek groups, structural neighbor scores and atlas |
| `logs/`, `pipeline_manifest.json` | Stage logs, commands, software versions, completion status and warnings |

The main interactive views, including family detail pages, are embedded in the HTML. Copy it alone for browsing; keep the output folders alongside it for downloads of full coordinates, alignments, HMMs and other files.

Rerun the same command to resume matching, checksum-verified work. Prediction can be enabled on a later rerun. Changing only labels, resources or TM-score preserves reusable upstream work where its own cache settings still match. Changed FASTA/reference inputs, MCL inflation or retrieval cutoffs require a new output directory. No unrelated output directory is overwritten. A partial report is written once sequence analysis finishes and refreshed when the full run completes.

Missing structures are bounded by the hit, mapping and candidate limits; lookup errors are retained separately. Sequence/structure similarity, NR labels, domain evidence and heme motifs support review, not experimentally validated EET function. HMMs are uncalibrated family profiles, and structural models do not establish heme occupancy.

## Advanced tools and checks

The original scripts remain usable independently. [README1.md](README1.md), [PROTEIN_WORKFLOW.md](PROTEIN_WORKFLOW.md), [NR_to_Structures_README.md](NR_to_Structures_README.md) and [README2.md](README2.md) document the component workflows. The repository's development tests run with `python -m pip install -r requirements-dev.txt` and `python -m pytest -q`. Real-tool tests require the executables on PATH; browser tests use `EET_BROWSER_EXECUTABLE`. Small coordinate fixtures are protein ATOM records from public PDB entries 1UBQ and 1CRN.
