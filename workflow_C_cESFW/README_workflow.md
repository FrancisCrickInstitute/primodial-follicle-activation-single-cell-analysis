# workflow_C_cESFW

Code for the cESFW (continuous Entropy Sort Feature Weighting) panels **Fig 1C, 1D and 1E**.
It starts from the CellRanger counts of the SC19235 scRNA-seq libraries (GEO GSE313647) and follows:

- the cESFW feature-selection script **written by Arthur Radley** (The Francis Crick Institute), [aradley/Taylor_Pregranulosa_Cells](https://github.com/aradley/Taylor_Pregranulosa_Cells)
  (commit `7bcb81a`, 2024-08-13). It is included in `arthur_radley/` from the author's public repository (copyright remains with the author; original
  files, the runnable version with minimal, commented changes and the list of changes are described in [`arthur_radley/README.md`](arthur_radley/README.md))
  and is **run unchanged by steps 02-03**;
- the cESFW package, [aradley/cESFW](https://github.com/aradley/cESFW) (commit `2a0efa6`, 2024-08-13; Radley, Boeing & Smith 2024, *Development* 151);
- the conventions of [aradley/cESFW_Embryo_Topology_Paper](https://github.com/aradley/cESFW_Embryo_Topology_Paper) (commit `031b302`) for the steps the published script does not contain (cell UMAP, ES ranking per label).

The workflow is python only. It targets the apptainer image **R 4.5.0 + python 3.10** (`r450.python310.ubuntu.22.04`), with a venv
built inside the image (`env_setup/setup_venv.sh`, `../env/requirements_python.txt`, `packages.txt`).

All input data are read-only and configured in `config.py` (environment variables `DATA_ROOT`, `CELLRANGER_DIR`,
`SAVED_CESFW_DIR`, `ORIG_H5AD`). Every output goes to `OUT_DIR` (figures, default `output/figures/`) and `WORK_DIR`
(intermediates, default `output/work/`). `config.py` refuses to write into the input folders.

## Step graph

```
00_cellranger (as run, documentation only)
   └─ <CELLRANGER_DIR>/FRO575A{1,2,3}/outs/filtered_feature_bc_matrix   [read-only]
        │
01_load_counts      ──► WORK_DIR/01_counts.npz, 01_cells.tsv, 01_genes.tsv   (19,717 cells; genes in > 30 cells)
02_cesfw_ess_eps    ──► runs A. Radley's script  arthur_radley/cESFW_feature_selection_workflow.py   [author: Arthur Radley]
   │                   (CellRanger + design/Figure1_Analysed_Metadata.csv)  ──► WORK_DIR/cesfw_objects/ (cESFW objects, ESSs.npy, EPs.npy,
   │                   Gene_Cluster.png, Saved_cESFW_Genes.npy), WORK_DIR/02_arthur_*   (heavy: 64 cores, 30-55 min, ~115 GB)
03_feature_weighting──► converts the script's outputs: WORK_DIR/03_cesfw_genes.tsv, 03_feature_weights.tsv, 03_top6000_gene_umap.tsv
04_cell_umap        ──► WORK_DIR/04_umap_<variant>.tsv, 04_embedding_comparison.tsv
05_kmeans_labels    ──► WORK_DIR/05_labels.tsv                               (k = 14, majority expert label per cluster)
06_es_ranking       ──► WORK_DIR/06_ranked_genes_<labelling>.tsv, 06_topN_vs_DatasetS5.tsv
        │                                   ▲
        ▼                                   │ REPRODUCE_PATH=recompute
fig_1C, fig_1D, fig_1E ──► OUT_DIR/*.pdf (+ .png)
        ▲
        │ REPRODUCE_PATH=saved_intermediate (default)
saved cESFW embedding (SAVED_CESFW_DIR), expert labels (ORIG_H5AD), Dataset S5 top 100 (reference_values/)
```

## Inputs and outputs per step

| step | inputs | outputs |
|---|---|---|
| 00_cellranger | FASTQs | `<CELLRANGER_DIR>/<limsID>/outs/` (exists; not re-run) |
| 01 | `CELLRANGER_DIR`, `design/samples.tsv`, `AR_FULL_META`, `AR_SUBSET_META`, `ORIG_H5AD` (obs `cellID`, `clusterName`) | counts of the 19,717 analysed cells; per-cell table with timepoint, expert label, saved embedding, AR cluster, Fig 1C flag |
| 02 | `CELLRANGER_DIR`, `design/Figure1_Analysed_Metadata.csv` (A. Radley's script reads the counts itself) | outputs of A. Radley's script: cESFW objects, 17,328 x 17,328 ESS and EP matrices, gene list; `02_arthur_*` (values the script keeps in memory: cells, feature weights, gene UMAP, counts) |
| 03 | steps 01, 02 | `03_cesfw_genes.tsv`, `03_feature_weights.tsv`, `03_top6000_gene_umap.tsv`, gene-UMAP plot; checks that the cell order of the cESFW objects equals step 01 (used by step 06) |
| 04 | steps 01, 03 | cell UMAPs (variants), comparison with the saved embedding, overlay plot |
| 05 | steps 01, 04 | k-means (k = 14) on the saved and the recomputed embeddings, majority labels, ARI tables |
| 06 | steps 02, 05, `reference_values/DatasetS5_ES_rank_top100.tsv` | ES-ranked genes per label (4 labellings), overlap with Dataset S5 |
| fig_* | saved inputs (default) or steps 01-06 | PDFs + PNGs in `OUT_DIR` |

Quarto sources are in `quarto/` (python chunks, jupyter engine). The same code is in `notebooks/` as Jupyter notebooks. Both run from this
folder (`config.py`, `py/`, `design/`, `reference_values/`).

Run the figures (saved path): `OUT_DIR=/path/out REPRODUCE_PATH=saved_intermediate quarto render quarto/fig_1C.qmd`, or with
the cluster runner `../slurm/run_notebooks.sh` (`WF=workflow_C_cESFW NOTEBOOKS="fig_1C.ipynb fig_1D.ipynb fig_1E.ipynb"`,
`NB_KERNEL=pfa_cesfw_venv_310`). Recompute path: run `01`-`06` and the `fig_*` notebooks with `REPRODUCE_PATH=recompute` on a node with
64 cores and >= 300 GB memory, setting `NB_TIMEOUT` (seconds per cell) above the default 3000 for step 02.

## Panel → script

| panel | script | default input (saved intermediate) | output PDF | expected match |
|---|---|---|---|---|
| Fig 1C | `fig_1C.qmd` | saved cESFW embedding (`Gunes_AR_Subset_AR_Metadata.csv`, 8,115 cells) + expert labels | `Fig1C_cESFW_UMAP_labels_saved.pdf` (+ k-means companions) | same coordinates; colours per cell (the published per-cluster assignment was not saved) |
| Fig 1D | `fig_1D.qmd` | Dataset S5 top 10 (`reference_values/`) + CellRanger counts | `Fig1D_ES_top10_heatmap_saved.pdf` (+ k-means-label companion) | identical 40 genes and order; heatmap values approximate |
| Fig 1E | `fig_1E.qmd` | saved embedding + CellRanger counts, log2(count+1) | `Fig1E_Gc3_ES_genes_UMAP_saved.pdf` | same data and colour scale |

`py/extract_dataset_s5.py` re-creates `reference_values/DatasetS5_ES_rank_top100.tsv` from the Dataset S5 PDF pages (144-453).
`reference_values/published_Fig1D_row_genes.tsv` lists the 40 Fig 1D genes as printed, next to Dataset S5 ranks 0-9.

## Parameters and notes

1. **Cells used for cESFW.** The script reads `Figure1_Analysed_Metadata.csv`, i.e. all **19,717** analysed cells of all cell types.
   That file was not saved; `py/make_figure1_metadata.py` recreates it in `design/` from the saved cESFW metadata (same cells and order; IDs
   written as `<barcode>_<library>`, as the script expects).
   This cell set gives exactly 17,328 cESFW features (`Used_Features`), the number of genes ranked in Dataset S5; the 8,115 Fig 1C cells
   alone give 15,044. The cell UMAP was also fitted on all 19,717 cells: the Fig 1C cells have identical coordinates in the full and the subset tables.
2. **Fig 1C cells.** The 8,115 cells of Fig 1C were selected by the Louvain clusters of the cESFW embedding (clusters 3, 5, 7, 8, 10,
   11, 13, 14, 16, 18, 22, 23), not by the expert labels. They include 8,087 Ep_1/Gc_1-5 cells and 28 others (Ot_1 17, Im_1 8,
   Mc_4 2, Mc_5 1). 771 Ep_1/Gc_1-5 cells (of 8,858) are not in Fig 1C. `CELL_SET=expert_EpGc` selects the expert cells instead.
3. **Gene set.** A. Radley's script takes the top **6,000** genes and keeps those with gene-UMAP x < 8 (its comments mention 4,000).
   The gene list of the original run (4,376 genes) was not saved. Running the script gives 4,532 genes; the x < 8 cut falls in a clear gap
   of the gene UMAP. The gene-UMAP layout depends on the umap-learn / numba / pynndescent versions and on the number of numba threads; none of 9
   package sets of 2022-2024 with 1-32 threads gives 4,376 (closest 4,400; `arthur_radley/README.md`).
4. **Not in the published code:** the cell UMAP settings, the k-means input/seed and the hand assignment of the 14 k-means clusters to
   labels. We use (a) UMAP variants compared with the saved embedding; the default `corr_scaled` (cESFW-scaled matrix, correlation
   metric, n_neighbors 50, min_dist 0.1, as in the cESFW embryo workflow) agrees best (Procrustes disparity 0.074 on the Fig 1C cells);
   (b) k-means on the 2-D embedding (seed 0); (c) a majority vote of the expert labels as the stand-in for the hand assignment. Because the hand
   assignment is unknown, the recomputed top-10 ES genes match Dataset S5 only partly (Ep_1 10/10, Gc_1 7, Gc_2 3, Gc_3 7, Gc_4 5); full ES ranks
   agree well (Spearman 0.92-0.99).
5. **k-means clusters.** `Fig1C_companion_kmeans14_clusters_*.pdf` shows the k-means result (k = 14).
6. **ES ranking (Dataset S5)** scores each gene against a 0/1 label vector over all 19,717 cells (`Calculate_Individual_ESS_EPs`), so the
   cells of other cell types count as "not in label".
7. **Fig 1D** rows: top-10 ES genes per label (Gc_1-Gc_4, Dataset S5). Columns: mean log2(count+1) per label × timepoint, z-scored per gene.
8. **Sample timepoints.** FRO575A1 is PD7 and FRO575A3 is E18.5 (`design/samples.tsv`); the timepoints come from the original cell metadata.
9. **Panel colours** were read from the published figure (`design/labels.tsv`, `figure_colour`); they differ from the expert cluster colours of Fig 1A.
10. **Software.** The original run used A. Radley's local python environment (versions not recorded). Here: python 3.10, numpy 1.26.4,
    umap-learn 0.5.7 and the other versions in `packages.txt` (plotly is needed because the script imports it). cESFW is installed with `--no-deps`,
    because its `setup.py` pins old numpy/pandas/scipy. With this stack the gene set does not depend on the number of threads.
    `CESFW_PYTHON` lets step 02 run the script with another python (venv) than the notebook kernel.

See `../docs/validation/validation_workflow_C_cESFW.md` for the validation runs.
