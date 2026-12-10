# A. Radley's cESFW feature-selection script

**Written by Arthur Radley (The Francis Crick Institute), from https://github.com/aradley/Taylor_Pregranulosa_Cells (commit 7bcb81a).
Copied from the author's public repository; copyright remains with the author.**
The MIT licence of this repository does not apply to the files in this folder.

The script uses the cESFW package (continuous Entropy Sort Feature Weighting; https://github.com/aradley/cESFW, commit `2a0efa6`):

> Radley A, Boeing S, Smith A. Branching topology of the human embryo transcriptome revealed by entropy sort feature weighting.
> *Development* 151(11): dev202832 (2024). https://doi.org/10.1242/dev.202832

## Files

| file | content |
|---|---|
| `original/cESFW feature selection workflow` | byte-identical copy of the script at commit `7bcb81a` (original file name, no extension) |
| `original/README.md` | byte-identical copy of the repository README at commit `7bcb81a` |
| `original/SOURCE.txt` | URL, commit hash, date, sha256 and git blob hash of both files |
| `cESFW_feature_selection_workflow.py` | the runnable version: the original with the minimal changes listed below |
| `CHANGES.diff` | `diff -u "original/cESFW feature selection workflow" cESFW_feature_selection_workflow.py` |

Helpers written for this code supplement (not by A. Radley) are outside this folder: `../py/make_figure1_metadata.py`
(recreates the cell list), `../py/arthur_runner.py` (stages the input folder, runs the script, records in-memory results) and
the workflow steps `../quarto/02_cesfw_ess_eps.qmd` / `03_feature_weighting.qmd` (and the matching notebooks).

## What the script does

It reads the three CellRanger libraries (FRO575A1, A2, A3; barcode suffixes -1, -2, -3), keeps the cells listed in
`Figure1_Analysed_Metadata.csv`, keeps genes detected in more than 30 cells, scales each gene (log2(x+1), clip at the 97.5th
percentile, divide by the maximum), runs cESFW (`Create_ESFW_Objects`, `Min_Minority_State_Cardinality = 30`;
`Parallel_Calculate_ESS_EPs`), masks the ESS matrix by EP > 0, keeps genes with more than 20 significant edges (iteratively),
ranks genes by the network-normalised feature weight, takes the top 6,000, embeds them with UMAP (`n_neighbors = 20`,
`min_dist = 0.1`, `random_state = 42`) and keeps the genes with gene-UMAP x < 8 (`Cluster_Use_Gene_IDs`).
It stops there; the cell embedding, k-means clustering and entropy-sort ranking are in workflow steps 04-06.

The code comments are A. Radley's and are kept unchanged, including comments that do not describe this dataset (for example the
timepoints written next to the three libraries, the "top 4000" genes where the code takes 6,000, and references to the human
embryo data of the cESFW example). The libraries are FRO575A1 = PD7, FRO575A2 = PD4, FRO575A3 = E18.5 (`../design/samples.tsv`).

## Inputs and outputs

| | path | content |
|---|---|---|
| input (read-only) | `$CESFW_INPUT_DIR/FRO575A{1,2,3}/outs/filtered_feature_bc_matrix/` | CellRanger 3 output: `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` (GEO GSE313647) |
| input (read-only) | `$CESFW_INPUT_DIR/Figure1_Analysed_Metadata.csv` | the analysed cells (index `<barcode>_<library number>`); shipped as `../design/Figure1_Analysed_Metadata.csv` |
| output | `$CESFW_OUTPUT_DIR/` | cESFW objects (`Used_Features.npy`, `Scaled_Matrix_Non_Zero_*.npy`, `Minority_State_Masses.npy`, `Sample_Cardinality.npy`, `Feature_Cardinality.npy`), `ESSs.npy`, `EPs.npy` (17,328 × 17,328 each, 2.4 GB), `Gene_Cluster.png`, `Saved_cESFW_Genes.npy` |

**Cell list.** The original `Figure1_Analysed_Metadata.csv` was not saved. Its only use in the script is its index. The same
19,717 cells are in the saved cESFW metadata of the original analysis (`Gunes_Stefan_Subset_AR_Metadata.csv`, IDs like
`AAACCCAAGACCATTC.1`). `../py/make_figure1_metadata.py` converts these IDs to `AAACCCAAGACCATTC_1` (the script turns `_` into `-`)
and keeps the column `Timepoints`. All 19,717 IDs match a CellRanger barcode after the script's suffix handling
(24,810 barcodes in the three libraries). The file is 459 kB and is shipped in `../design/`, so the script runs from the
CellRanger files alone.

## How to run

Environment: python 3.10 inside the image `r450.python310.ubuntu.22.04` with the venv of `../../env/requirements_python.txt`
(cESFW commit `2a0efa6` installed with `--no-deps`; numpy 1.26.4, pandas 2.2.3, scipy 1.13.1, umap-learn 0.5.7, numba 0.60.0,
pynndescent 0.5.13, scikit-learn 1.5.2, matplotlib 3.9.4, multiprocess 0.70.14, p_tqdm 1.4.0, plotly 5.18.0;
`../env_setup/setup_venv.sh`). plotly is needed only because the script imports it.

Resources: the ESS/EP step uses `CESFW_CORES` processes. Validation run: 64 cores, 54 min wall time, 114 GB peak memory.

Within workflow C (recommended): step `02_cesfw_ess_eps` runs the script and step `03_feature_weighting` converts its outputs
(see `../README_workflow.md`). Stand-alone:

```bash
# from workflow_C_cESFW/ ; py/arthur_runner.py creates the input folder as symbolic links (nothing is written to the CellRanger folders)
python py/arthur_runner.py --cellranger-dir /path/to/cellranger --metadata design/Figure1_Analysed_Metadata.csv \
    --input-dir /path/to/run/input --output-dir /path/to/run/output --record-dir /path/to/run/record --cores 64

# or directly, with an input folder that has the layout above
export CESFW_INPUT_DIR=/path/to/input  CESFW_OUTPUT_DIR=/path/to/output  CESFW_CORES=64  MPLBACKEND=Agg
python arthur_radley/cESFW_feature_selection_workflow.py
```

| variable | meaning |
|---|---|
| `CESFW_INPUT_DIR` | folder with `FRO575A{1,2,3}/outs/filtered_feature_bc_matrix/` and `Figure1_Analysed_Metadata.csv` (read only) |
| `CESFW_OUTPUT_DIR` | new folder for the cESFW objects and results |
| `CESFW_CORES` | processes for `Parallel_Calculate_ESS_EPs` (default 3, as in the original) |
| `MPLBACKEND=Agg` | headless plotting (matplotlib also falls back to Agg when there is no display) |

## Changes to the original (complete list)

Every changed or added line carries the comment `# [code supplement] <reason>`. All other lines, comments and variable names
are unchanged. Line numbers: original → runnable version.

| original line | new line | change | reason |
|---:|---:|---|---|
| – | 10 | added `import os` | input/output folders and cores from environment variables |
| 23 | 24 | `Gunes_path` = `$CESFW_INPUT_DIR` instead of a personal Dropbox path | the original folder was both input and output; inputs must stay read-only |
| – | 25 | added `Gunes_output_path` = `$CESFW_OUTPUT_DIR` | separate output folder |
| 26, 28, 29, 33, 36, 37, 41, 44, 45 | 28, 30, 31, 35, 38, 39, 43, 46, 47 | `barcodes.tsv`, `features.tsv`, `matrix.mtx` → `.gz` | CellRanger 3 writes gzipped files (pandas and scipy read them directly) |
| 110 | 112 | `Create_ESFW_Objects(Gunes_output_path, …)` | write the cESFW objects to the output folder |
| 116 | 118 | `Parallel_Calculate_ESS_EPs(Gunes_output_path, Use_Cores=int(os.environ.get("CESFW_CORES", "3")))` | output folder; cores from `CESFW_CORES` |
| 117, 118 | 119, 120 | `np.save` of `ESSs.npy` / `EPs.npy` uncommented, output folder | the next lines load these files |
| 122-124 | 124-126 | `np.load` from `Gunes_output_path` | the objects are in the output folder |
| 244 | 246 | `plt.show()` → `plt.savefig(Gunes_output_path + "Gene_Cluster.png", dpi=600)` | headless run; file name from the commented line 242 |
| 252 | 254 | `np.save` of `Saved_cESFW_Genes.npy` uncommented, output folder | save the gene list for the later steps |

19 lines changed, 2 lines added (`CHANGES.diff`).

## Validation

End-to-end run of `cESFW_feature_selection_workflow.py` in the image (python 3.10.0) with the venv above, 64 cores
(cluster job 66322635; 54.3 min, peak memory 114 GB):

| quantity | value |
|---|---:|
| cells (rows of `Gunes_Data` after the cell list) | 19,717 |
| genes detected in > 30 cells | 18,201 |
| `Used_Features` (cESFW features) | 17,328 |
| genes after the edge filter (> 20 significant edges) | 14,190 |
| top-ranked genes | 6,000 |
| genes with gene-UMAP x < 8 (`Cluster_Use_Gene_IDs`) | **4,532** |

- `ESSs.npy` and `EPs.npy` are bit-identical (max |difference| 0) to those of the earlier independent re-implementation in this
  repository, as are `Used_Features` (same order), the other cESFW objects, the edge-filtered genes, the feature weights and the order of the top
  6,000 genes. The 4,532 genes are the same set.
- The script prints two warnings with this stack (pandas `FutureWarning` for positional `Series` indexing on runnable line 93;
  a numba notice that the TBB threading layer is disabled). Neither changes the result.

**Gene-UMAP cut (x < 8).** The original run kept 4,376 genes; that gene list was not saved. Everything up to the top 6,000 genes is
deterministic and identical with every package set tested. The gene UMAP (`random_state = 42`) is deterministic for a given package set
and number of numba threads, but its layout changes with umap-learn / numba / pynndescent versions and with the number of threads.
The post-ESS part of the script was run on the saved ESS/EP matrices with 9 package sets (numpy 1.23.5 or 1.26.4 with umap-learn
0.5.3-0.5.6 and numba, pynndescent and scikit-learn versions of the same period, plus the stack above) and 1, 2, 4, 6, 8, 10, 12,
16, 24 and 32 threads (90 runs + 20 replicate runs, all replicates identical):

- no combination gives 4,376 genes; the closest is 4,400 (umap-learn 0.5.4-0.5.6, 1 thread);
- the most frequent results are 4,532 (44 runs) and 4,533 (17 runs); in 62 of 90 runs the cut x < 8 falls in the largest gap of
  the layout, between a group of 4,532-4,534 genes and the rest; in the other runs it cuts through a group of genes (e.g. 4,400);
- for umap-learn 0.5.4-0.5.6, numpy 1.23.5 and 1.26.4 give identical results (for 0.5.4 also with numba 0.57.1 vs 0.58.1);
  for umap-learn 0.5.3 the numpy 1.26.4 set needs numba 0.58.1 instead of 0.56.4, and the results differ at 6 of 10 thread counts;
- with umap-learn 0.5.7 / numba 0.60.0 (the environment above) the result is
  4,532 for every thread count tested.

The environment above is therefore kept for the script; no older package set reproduces 4,376. The cut and all other parameters
are used as written by A. Radley.

Details, job IDs and the full version grid: `../../docs/validation/validation_workflow_C_cESFW.md`.
