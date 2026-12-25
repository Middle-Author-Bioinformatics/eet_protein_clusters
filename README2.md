# Predict missing proteins and cluster structures

Your supplied listing contains **2,409 selected structure files for 4,984 proteins (48.3%)**. That leaves **2,575 proteins without a listed final structure file**. The 1,419 CIF files inside `cache/structures/` are candidate files, not another 1,419 completed proteins. The listing cannot tell us which selected files are exact matches, homologs, or partial chains; the workflow reads `results.tsv` to recover that distinction.

The supplied HTML contains annotations for all 4,984 proteins across 512 sequence families. Original protein IDs and these family labels are retained throughout. Structural clusters get their own `SC...` labels.

## Open your annotations now

Open `annotation_browser/sequence_structure_annotations.html` in a browser. It is self-contained and lets you search protein IDs, genes, NR products, taxa and domains; filter sequence families and file availability; inspect family evidence; and export filtered annotations as TSV. `annotation_browser/protein_annotations.tsv` provides the same joined annotations in a spreadsheet-friendly table. `annotations_original.json` preserves the full source annotation records.

For working coordinate links in this preliminary browser, put the HTML directly inside `~/Marquette/eet/protein_structures`, beside its existing `structures/` folder. This preview uses only the supplied directory listing; coordinate confidence, exact/homolog status and structural clusters are filled in by the server workflow below.

## Install the small analysis environment

Extract this ZIP into `~/Marquette/eet/protein_structures`. Keep `structure_followup.py` and `report_template.html` together. Your annotation data are already included in `annotation_browser/annotations_original.json`; you can also supply the original HTML instead.

```bash
cd ~/Marquette/eet/protein_structures
conda env create -f structure_tools.yml
conda activate structure-tools
chmod +x structure_followup.py
```

This installs Python, Biopython and Foldseek. It uses your own coordinate files and does not download the full AlphaFold/PDB database or an alignment database. Keep using your existing `esmfold` environment for inference; the script does not change it.

## 1. Prepare annotations, selected chains and prediction jobs

```bash
./structure_followup.py prepare \
  -i . \
  -a annotation_browser/annotations_original.json \
  -o structure_analysis
```

The input is your existing `nr_to_structures.py` output directory, containing `results.tsv` and `queries.unique.faa`. The script recovers each original sequence using `representative_query`; you do not need query PDB files or a separate FASTA of structures. If `queries.unique.faa` is unavailable, supply the original sequence FASTA with `--fasta proteins.faa`.

This step:

- Joins per-sequence annotations to inherited family annotations using exact protein/family IDs.
- Extracts the selected **author chain** from each retrieved structure's first model, removing other chains and nonprotein ligands from clustering inputs. The original full files remain available.
- Deduplicates repeated uses of the same coordinate file/chain for clustering.
- Queues unresolved sequences for ESMFold. Identical query sequences are predicted once and mapped back to every original protein.
- Writes `preparation_summary.json`, including exact queue counts and sequence-length statistics, `to_predict.faa`, `prediction_jobs.tsv`, `protein_annotations.tsv`, and `structure_report.html`.

By default, the existing close homolog structures are retained. **To predict your actual query sequences wherever the current coordinates are a homolog or partial match**, add `--predict-nonexact` during preparation. Use a separate output directory for this alternative:

```bash
./structure_followup.py prepare -i . -a annotation_browser/annotations_original.json \
  -o structure_analysis_nonexact --predict-nonexact
```

Use the chosen analysis directory in every later command. This can produce more than 2,575 prediction jobs before sequence deduplication. Retrieval errors and missing acceptable hits are both queued; “no structure found by this retrieval” is not proof that no structure exists anywhere.

## 2. Cluster the available structures immediately

You can do this before waiting for predictions:

```bash
./structure_followup.py cluster -o structure_analysis -t 40
```

The initial settings use Foldseek TM-align, a **query-normalized TM-score above 0.5** and **80% coverage of both coordinate chains**, without a minimum amino-acid identity. These are exploratory whole-protein settings. The command uses single-step greedy clustering to keep membership tied to representative comparisons; it is not an all-pairs guarantee. Foldseek prefiltering can miss relationships, and full-length clustering can separate proteins that share only one domain.

Outputs:

- `structure_report.html`: searchable annotations with structural cluster filters and coordinate links.
- `structure_clusters.tsv`: one row per original protein, with source, exact/homolog/predicted status, confidence, annotations, sequence family and structural cluster. Proteins still missing models remain in the table.
- `model_clusters.tsv`: one row per unique coordinate model. Multiple protein assignments to one template are not independent structural observations.
- `cluster_summary.tsv`: structural clusters, protein counts, unique model counts and original family products.
- `foldseek_runs/`: exact commands, Foldseek version, memberships and logs for each clustering run.

To inspect the report on another computer, copy the analysis directory including `chains/` and `predictions/`. Links to the original downloaded complexes also need the original retrieval directory. Cluster labels may change when you add models or alter thresholds; each run's raw membership table is retained.

## 3. Benchmark ESMFold on TheBelly

```bash
conda activate esmfold
python structure_followup.py predict -o structure_analysis \
  --device cpu -t 40 --chunk-size 128 --limit 10
```

The benchmark selects up to ten pending **distinct sequences spread across the length range**, using four recycles. It records per-protein length, inference time, mean CA pLDDT and the fraction of residues with pLDDT ≥70 in `prediction_attempts.jsonl`. It keeps these models, so the main run reuses them.

ESMFold supports CPU-only inference and needs no MSA database. For thousands of proteins, measure your own CPU times before committing the server. Long proteins can be much more expensive than short ones; a single average runtime can be misleading. `--max-length 1024` optionally limits a first pilot to shorter sequences, leaving longer ones pending. Inspect `prediction_jobs.tsv` and the length statistics before running the longest proteins. Reducing `--chunk-size` to 64 can reduce memory use at a speed cost. One ESMFold process reuses its loaded model; do not launch 40 separate model-loading processes.

If imports fail, check the installed environment before changing it:

```bash
python -c 'import torch, esm; print(torch.__version__); print(hasattr(esm.pretrained, "esmfold_v1"))'
```

The first successful model load may download pretrained weights. The runner uses the original `fair-esm` ESMFold API (`esm.pretrained.esmfold_v1`), not the separate ESM3/ESM SDK package. Biopython and Foldseek are not needed inside the prediction environment.

## 4. Predict the rest and update clusters

After the pilot, omit `--limit` to process all remaining eligible sequences:

```bash
python structure_followup.py predict -o structure_analysis \
  --device cpu -t 40 --chunk-size 128

conda activate structure-tools
python structure_followup.py cluster -o structure_analysis -t 40
```

Rerunning `predict` skips completed models after checking their sequence and file hashes. Failed models are logged and retried on the next run. Sequences containing ambiguous/nonstandard residues (including `X`, `B`, `Z`, `J`, `U`, `O`) are recorded in `unsupported_sequences.tsv` and skipped instead of being silently substituted; review those inputs separately. The prediction runner requires the 20 standard amino acids so it can verify a complete coordinate sequence. Completed PDBs and JSON metadata are in `predictions/`, and successful query predictions replace homolog templates in subsequent clustering.

A GPU machine can use the same prepared analysis directory and `--device cuda` in a working CUDA ESMFold environment. Copy the completed analysis directory back and rerun clustering. A GPU is the more practical option for a large queue if CPU benchmark times are too long. The script runs only locally; it does not submit sequences to an external prediction service.

Optionally exclude low-confidence predicted models from clustering with `cluster ... --min-plddt 70`. This filters whole predicted models by **mean** pLDDT, not individual low-confidence domains. Experimental PDB B-factors are never treated as pLDDT. Rows for excluded proteins are still present in the report.

## Interpretation and checks

These are monomer protein-coordinate comparisons. Neither a similar fold nor high pLDDT establishes EET activity. ESMFold does not place hemes or establish heme occupancy, oligomeric state or membrane orientation. Use your domains, sequence motifs and genomic context alongside the structural families. Low-confidence segments and uncertain domain arrangements can affect whole-protein clustering.

The attached export was checked against all 4,984 original IDs and all 2,409 selected filenames. Functional checks cover annotation joins, selected author chains, ligand removal, template/sequence deduplication, prediction resume and failure handling, provenance, report escaping, and real Foldseek clustering of small public coordinate examples. Neural inference was exercised with a stub: **ESMFold weights and your actual sequences were not run here**.

To rerun the included checks in an environment with Biopython and pytest:

```bash
FOLDSEEK="$(command -v foldseek)" python -m pytest -q tests
```

Primary software documentation:

- ESMFold CPU and chunking implementation: https://github.com/Biohub/esm-archive/blob/main/scripts/fold.py
- ESMFold inference API: https://github.com/Biohub/esm-archive/blob/main/esm/esmfold/v1/esmfold.py
- Foldseek installation, structural search and clustering: https://github.com/steineggerlab/foldseek
- Small coordinate test fixtures: https://www.rcsb.org/structure/1UBQ and https://www.rcsb.org/structure/1CRN (protein ATOM records only).
