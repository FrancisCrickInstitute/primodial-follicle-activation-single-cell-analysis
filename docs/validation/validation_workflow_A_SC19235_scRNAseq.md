# Validation: workflow_A_SC19235_scRNAseq (Fig 1A, 1B, Supp 1A, 1B, 1C, Supp 2B; scRNA-seq values of Fig 3C)

Environment: apptainer `r450.python310.ubuntu.22.04.v3.sif` with R 4.5.0, Seurat 5.5.0, SeuratObject 5.4.0, uwot 0.2.4, glmGamPoi 1.14.3, ComplexHeatmap 2.24.1, ggplot2 4.0.3; python 3.10 venv with rpy2/nbconvert for the notebooks.
Runs used `slurm/render_figures.sh` (purl + Rscript) and `slurm/run_notebooks.sh` (nbconvert), submitted by a site script kept outside the repo.
Run root: `<VALIDATION_DIR>/A_scRNAseq/`. Inputs by role: `<CELLRANGER_DIR>`, `<ORIGINAL_SEURAT_OBJECT>`, `<ORIGINAL_SUBCLUSTER_OBJECT>`, `<ORIGINAL_MARKER_TABLE>`.

## Jobs

| job | run dir | mode | result |
|---|---|---|---|
| 65985303, 65985433 | `inspect` | – | read the command logs, meta.data and embeddings of the original objects (parameters as run) |
| 65985750/51 | – | both | failed at once: `preamble.sh` now needs `IMG`/`VENV` (site script updated) |
| 65985793 | `saved_run1` | saved_intermediate | all 8 figure scripts OK (first look) |
| 65985794 | `recompute_run1` | recompute 01–05 + figs | 01–02 OK; 03 failed at its last plot (Seurat 5 column names `umap_1`); 05 failed (`avg_expr_log1p` with one group); UMAP r = 0.68 → investigated |
| 65986613 | `umap_diag` | diagnostic | uwot variants on the original and recomputed PCA |
| 65986787 | `recompute_run2` | recompute, Seurat 3.1.5 integration weights | PCA r = 1.000, UMAP r = 0.86, 17 clusters (ARI 0.876); 05 OK (identical markers) |
| 65987077, 65987482 | `umap_diag` | diagnostic | Seurat 5 reproduces the original SNN graph and clusters from the original PCA; UMAP sensitivity test |
| 65987196 | `recompute_run3` | recompute + as-run integration-gene order | 18 clusters, ARI 1.000 |
| 65986788, 65987197 | `saved_run2/3` | saved_intermediate | figure fixes (Fig 1B scaling, outline, legend) |
| **65987770** | **`recompute_final`** | **recompute 01–05 + all figures** | **OK, assessed below** |
| **65987771** | **`saved_final`** | **saved_intermediate, all figures** | **OK, assessed below** |
| **65987772** | **`nb_saved_final`** | **notebooks, saved_intermediate** | **OK; all tables identical to `saved_final`** |
| **65987773** | **`nb_recompute_final`** | **notebooks 01–05 + figures, recompute** | **OK; all tables identical to `recompute_final`** |
| 65998929/30, 65998973/74 | `*_final_figs2/3` | both, fig_S1B / fig_S1C only | cosmetic re-render (outline round the Gc cells; legend padding) |
| 66000063, 66000556, 66001564, 66002017 | `umap_asrun` | legacy R 3.6.0 installation | UMAP re-run with the 2021 software (see follow-up) |
| 66000107, 66000970, 66001563, 66002016 | `umap_asrun` | R 4.5 image + uwot 0.1.10 library | pinned-uwot tests (see follow-up) |
| 66002346, 66002347 | `nb_saved_final2`, `nb_recompute_final2` | notebooks, both modes | re-run after the kernelspec change |

## Per-panel verdict

Side-by-side images (published | saved_intermediate | recompute): `compare/compare_A_<panel>.png`.

| panel | saved_intermediate | recompute | details |
|---|---|---|---|
| Fig 1A | **reproduced** | **reproduced-with-differences** | Saved path: same embedding, 18 expert names and colours, legend "Cluster Names". Label positions are automatic, and the title boxes and ovary drawings are manual. Recompute: identical cells and clusters (ARI 1.000), but a different UMAP layout (Procrustes r = 0.848; see below). |
| Fig 1B | **reproduced (no original script)** | **reproduced (identical values)** | Re-drawn with Seurat DotPlot definitions (percent > 0; scaled average). Colours and dot sizes follow the published pattern (e.g. Pax8/Gc_5, Inha/Gc_3–4, Gng13/Gc_1). The published colour-bar labels (0–4) and the lighter Mki67/Gc_4 dot in the separate proliferation panel are not reproduced. |
| Supp 1A | **reproduced** | **reproduced-with-differences** | Same values. Hand-drawn outlines and cell-type boxes are not reproduced; the recompute shows the new UMAP layout. |
| Supp 1B | **reproduced** | **reproduced** | Sub-cluster UMAP of the 2022 run (7,701 Gc cells): same shape, timepoint and phase colours. Recompute: same 7,701 cells, sub-cluster UMAP Procrustes r = 0.998, phase agreement 98.6 %. The inset is the full UMAP (new layout in the recompute). The outline is a convex hull, not hand-drawn. |
| Supp 1C | **reproduced** | **reproduced** | Same 40 genes; values per cluster × timepoint as published. Recompute: markers identical (below). The order of the four row blocks follows the dendrogram of ComplexHeatmap 2.24 (Gc_1, Gc_4, Gc_3, Gc_2 genes from top), not the published order (Gc_2, Gc_4, Gc_3, Gc_1). |
| Supp 2B | **reproduced** | **reproduced** | Titles identical: Tnni3 5,787/19,717 (29.4 %), Slfn9 2,925 (14.8 %), Cdc20 3,531 (17.9 %), Hsd17b1 3,440 (17.4 %); same cluster order and colours. |
| Fig 3C (scRNA-seq values) | **hand-off table** | **hand-off table (identical)** | `Fig3C_scRNA_Gc1-4_by_timepoint_average_expression.tsv`: 31,055 genes × 12 groups (log1p of mean expm1), plus log2(value / row mean) for the 22,516 genes with non-zero mean. The heatmap is drawn by the bulk workflow. |
| Text | **reproduced** | **reproduced** | 24,810 CellRanger cells (8,210 / 7,587 / 9,013); 19,717 after QC; Tnni3 in 128/1,108 Oo_1 cells = 11.6 %. |

## Recompute (R 4.5 / Seurat 5.5 from the CellRanger matrices, job 65987770)

- **QC:** 24,810 → 19,717 cells (PD7 9,013 → 7,650; PD4 7,587 → 6,240; E18.5 8,210 → 5,827). Identical to the original object, and 100 % of cell IDs match.
- **Integration:** same 2,000 integration genes and the same anchor numbers as the 2021 log (9,889 / 4,934 / 5,881).
- **PCA:** identical to the original (Procrustes r = 0.99999999999; |cor| ≥ 0.999999999997 for PCs 1–10; max |Δ| = 0.0012).
- **Clusters:** 18 vs 18, ARI = 1.000. The cross-tab is diagonal, so the majority mapping equals the imported annotation for every cell.
- **Cell-cycle phase:** 98.9 % agreement with the original `Phase`.
- **UMAP:** Procrustes r = 0.848 against the published embedding (overlay: `compare/compare_A_recompute_umap_overlay.png`). Islands and neighbourhoods are the same, but their arrangement differs (e.g. the Gc arc is mirrored relative to the Mc islands).
- **Sub-clustering (Supp 1B):** 7,701/7,701 cells, sub-cluster UMAP Procrustes r = 0.998, phase agreement 98.6 %. The sub-cluster ARI is 0.760, but those clusters are not used by any panel.
- **Markers (Supp 1C):**

| cluster | markers recompute | markers saved | overlap | top-10 overlap | Pearson logFC | max abs ΔlogFC | max abs Δ avg_intensity |
|---|---|---|---|---|---|---|---|
| Gc_1 | 1856 | 1856 | 1856 | 10 | 1 | 1.0e-07 | 1.0e-14 |
| Gc_2 | 958 | 958 | 958 | 10 | 1 | 4.1e-07 | 1.0e-14 |
| Gc_3 | 1385 | 1385 | 1385 | 10 | 1 | 6.1e-07 | 4.4e-15 |
| Gc_4 | 1473 | 1473 | 1473 | 10 | 1 | 9.9e-08 | 1.0e-14 |

- **Value tables:** the Fig 1B, Supp 1C, Supp 2B, Fig 3C and text tables are identical (max |Δ| = 0) between the saved_intermediate, recompute and both notebook runs.

### Keeping the UMAP shape: what was tried

| change | effect on the main UMAP (Procrustes r vs published) |
|---|---|
| Seurat 5 defaults for everything except the as-run parameters (run 1) | 0.679; 19 clusters (ARI 0.911); 30-NN overlap of the PCA vs original 0.84 |
| uwot settings on the recomputed run-1 PCA: RNG pcg / tausworthe / deterministic, approx_pow, binary edge weights, init_sdev, spca init | 0.54–0.87 (no setting recovers the layout) |
| **Seurat 3.1.5 integration weights** (`FindWeights_seurat315`: exact neighbours, k+1 with the first dropped, non-unique anchor cells, kernel exp(−d·s/2)) | PCA r 0.998 → 1.000; UMAP 0.861; 17 clusters (ARI 0.876) |
| **+ integration genes in the as-run order** (8 tied positions, which change the irlba start vector) | PCA identical, 18 clusters, ARI 1.000; UMAP 0.848 |
| Seurat 5 FindNeighbors/FindClusters on the *original* PCA | SNN graph identical (max diff 0), ARI 1.000 |
| uwot 0.2.4 on the *original* PCA (seed 42; seeds 1 / 7 / 123) | 0.941 (0.910 / 0.918 / 0.861) |
| original PCA + Gaussian noise of sd 1e-6 / 1e-4 / 1e-2 (PCA sd 4.85) | 0.822 / 0.839 / 0.820 |

Conclusion: the integration, PCA and clustering of the published object are reproduced exactly. The global UMAP arrangement is not reproducible across software stacks. A perturbation of 1e-6 in the PCA already changes it as much as the recompute does, and the uwot version alone (0.1.10 → 0.2.4) gives r = 0.94. The published layout is therefore drawn from the saved embedding (`saved_intermediate`, default). The recompute path re-creates the analysis and all cluster-level results.

### Follow-up: can the published UMAP be regenerated with the 2021 software?

The 2021 UMAP came from a single call, logged in the object's command slot: `RunUMAP(OsC, reduction = "pca", dims = 1:30)`, 2021-10-12 12:55:52.
Arguments: `umap.method = "uwot"`, `n.neighbors = 30`, `n.components = 2`, `metric = "cosine"`, `learning.rate = 1`, `min.dist = 0.3`, `spread = 1`, `set.op.mix.ratio = 1`, `local.connectivity = 1`, `repulsion.strength = 1`, `negative.sample.rate = 5`, `uwot.sgd = FALSE`, `seed.use = 42`, `n.epochs = NULL` (200 epochs).
It did not use umap-learn, it stored no model (`reductions$umap@misc` is empty) and it ran on one thread.
The 2021 log reports 880,746 positive edges and "Initializing from normalized Laplacian + noise".

Library of that run (R 3.6.0 site library, versions and build dates):

| package | version | built |
|---|---|---|
| uwot | 0.1.10 | 2021-03-09 |
| RcppAnnoy | 0.0.19 | 2021-10-25 (rebuilt after the run; earlier version unknown) |
| irlba | 2.3.3 | 2019-06 |
| RSpectra | 0.16-0 | 2020-07 |
| FNN | 1.1.3 | 2019-06 |
| dqrng | 0.3.0 | 2021-10-25 |
| RcppProgress | 0.4.2 | 2020-07 |
| Rcpp | 1.0.8.3 | 2022-04 |
| Matrix | 1.3-2 | 2022-03 |
| Seurat | 3.1.5 | 2020-07 |

Tests (all cluster jobs; Procrustes r against the published UMAP; "edges" = positive edges of the fuzzy graph):

| environment | neighbours | input PCA | edges | r |
|---|---|---|---|---|
| original R 3.6.0 / Seurat 3.1.5 / uwot 0.1.10 installation, re-run today (Seurat call and direct uwot call identical) | Annoy | original | 880,746 | 0.968 |
| same, other `RNGkind` settings (10 variants) | Annoy | original | 880,746 | 0.935–0.985 |
| same | exact cosine kNN | original | 876,616 | 0.766 |
| same | Annoy | recomputed | 880,346 | 0.850 |
| R 4.5 image, uwot 0.1.10 + RcppAnnoy 0.0.19 (CRAN archive, separate library) | Annoy | original | 876,608 | 0.941 |
| R 4.5 image, uwot 0.1.10 + RcppAnnoy 0.0.18 + dqrng 0.2.1 | Annoy | original | 876,608 | 0.941 |
| R 4.5 image, uwot 0.2.4 (Seurat 5 RunUMAP) | Annoy | original | 876,608 | 0.941 |
| R 4.5 image, uwot 0.1.10 or 0.2.4 | Annoy | recomputed (raw / sign-aligned) | 876,412 | 0.848 |
| R 4.5 image, uwot 0.1.10 | Annoy | recomputed, rounded to 6 / 4 decimals | – | 0.840 / 0.841 |
| R 4.5 image, uwot 0.1.10 or 0.2.4 | exact cosine kNN | original / recomputed | 876,616 / 876,618 | 0.700 / 0.770 |
| R 4.5 image, uwot 0.1.10 or 0.2.4, kNN result of the legacy run injected | legacy Annoy | original | 880,746 | 0.973 (0.984 vs the legacy re-run) |

Old RSpectra 0.16-0, irlba 2.3.3 and FNN 1.1.3 do not compile against the R 4.5 toolchain, so the image runs used the installed versions.
Seurat 5 cannot be loaded with uwot 0.1.10 (it imports `uwot::umap2`), so these runs called uwot directly with the Seurat 3.1.5 arguments.

Findings:
1. In the R 4.5 image, uwot 0.1.10 and 0.2.4 give identical embeddings. The uwot version is not the cause.
2. The neighbour graph built by Annoy depends on the compiled RcppAnnoy. Only the original installation rebuilds the 2021 graph (880,746 edges).
3. Even with the identical graph and seed, the layout differs: original installation re-run today r = 0.968; the image with the injected 2021 graph r = 0.973. The optimisation amplifies last-bit floating-point differences (compiler, system math library). The same rerun with Knuth-TAOCP reaches 0.985, which shows how sensitive the result is to the random stream.
4. Rounding or sign changes of the recomputed PCA do not help (r 0.840–0.848).

Conclusion: the published UMAP cannot be regenerated exactly, not even with the original software on today's systems. No `UMAP_IMPL` switch was added and no pinned-uwot lockfile was recorded, because pinning uwot does not change the result in the image.
The repo keeps the published layout through the saved embedding (default path). The recompute path documents an equivalent layout with identical clusters (r = 0.85).

## Changes made to the workflow folder in this validation loop

1. `R/functions.R`
   - `FindWeights_seurat315()` (as-run integration weights), used by `integrate_as_run()`.
   - Optional as-run order of the integration genes.
   - `avg_expr_log1p()` handles a single group.
   - Fig 1B colour = scaled average.
   - Fig 1A labels at whole-data medians.
   - Supp 1B outline trimmed to the main Gc island.
   - Heatmap legend font.
2. `config.R`: `INTEGRATION_WEIGHTS` (default `seurat3`), `FEATURE_ORDER_TXT`, `PROTECTED_DIRS`.
3. `design/integration_features_as_run.txt`: the 2,000 integration genes in the order stored in the original object.
4. `03_annotation_import.qmd`: embedding column names for Seurat 5.
5. `05_gc_marker_dge.qmd`: added max |ΔlogFC| to the comparison.
6. `fig_S1C.qmd`: legend padding.
7. Notebooks regenerated from the qmd files; kernelspec changed to the generic `python3` (re-run: `nb_saved_final2`, `nb_recompute_final2`).
8. `README_workflow.md`: UMAP reproducibility paragraph (follow-up above).
