# workflow_A_SC19235_scRNAseq

Code supplement for the conventional single-cell RNA-seq analysis of whole mouse ovaries at E18.5, PD4 and PD7
(10x Chromium 3', libraries FRO575A1–A3, GEO GSE313647).
It covers Fig 1A, Fig 1B, Supp Fig 1A–C, Supp Fig 2B and the scRNA-seq values of Fig 3C. The cESFW panels (Fig 1C–E) are in `workflow_C_cESFW`.
It targets one environment: the apptainer image **R 4.5.0 + python 3.10** (`env/`), with the packages in `packages.txt`.

All original data are read-only inputs, set in `config.R` (USER SETTINGS block or environment variables).
Every output goes to `OUT_DIR` (figures, default `output/figures/`) and `WORK_DIR` (intermediates, default `output/work/`).
`config.R` refuses to write into the input folders (and into any folder listed in `PROTECTED_DIRS`).

## Step graph

```
00_cellranger (as run 2020-01, documentation only)
   └─ <CELLRANGER_DIR>/<limsID>/outs/filtered_feature_bc_matrix        [read-only, GEO GSE313647]
        │
01_qc_object_build.qmd ──► WORK_DIR/01_sample_list.rds        (per-sample QC, LogNormalize, vst HVGs, cell-cycle scores)
02_integration_clustering.qmd ──► WORK_DIR/02_integrated.rds  (CCA integration, PCA 30, UMAP, Louvain res 0.3)
03_annotation_import.qmd (design/clusters.tsv, <ORIGINAL_SEURAT_OBJECT>) ──► WORK_DIR/03_annotated.rds, compare/
04_granulosa_subclustering.qmd ──► WORK_DIR/04_subcluster_light.rds, compare/   (Gc_1–Gc_5, Supp Fig 1B)
05_gc_marker_dge.qmd ──► WORK_DIR/05_gc_marker_long_table.tsv, compare/          (Gc_1–Gc_4 markers, Supp Fig 1C)
        │                                    ▲
        ▼                                    │ REPRODUCE_PATH=recompute
fig_1A, fig_1B, fig_S1A, fig_S1B, fig_S1C, fig_S2B, fig_3C_sc_values, fig_text_numbers ──► OUT_DIR/*.pdf, *.tsv
        ▲
        │ REPRODUCE_PATH=saved_intermediate (default)
<ORIGINAL_SEURAT_OBJECT>, <ORIGINAL_SUBCLUSTER_OBJECT>, <ORIGINAL_MARKER_TABLE>   [read-only]
```

## Inputs and outputs per step

| step | inputs | outputs |
|---|---|---|
| 00_cellranger | FASTQs (flowcells 191206_K00102_0432, 191217_K00102_0438) | `<CELLRANGER_DIR>/<limsID>/outs/` (not re-run; see `00_cellranger/README.md`) |
| 01 | `CELLRANGER_DIR`, `design/samples.tsv`, `design/cell_cycle_genes.tsv` | `01_sample_list.rds`, `01_qc_cell_counts.tsv` |
| 02 | `01_sample_list.rds`, `design/integration_features_as_run.txt` | `02_integrated.rds`, `02_anchor_features.txt` |
| 03 | `02_integrated.rds`, `design/clusters.tsv`, `ORIGINAL_SEURAT_OBJECT` (cell → original cluster) | `03_annotated.rds`; `compare/03_*` (cell counts, cross-tab, ARI, Procrustes, overlay image) |
| 04 | `03_annotated.rds`, `ORIGINAL_SUBCLUSTER_OBJECT` (comparison only) | `04_subcluster_light.rds`, `04_subcluster.rds`, `compare/04_subcluster_comparison.tsv` |
| 05 | `03_annotated.rds` (counts + data), `ORIGINAL_MARKER_TABLE` (comparison only) | `05_gc_marker_long_table.tsv`, `compare/05_marker_comparison.tsv` |
| fig_* | original objects/tables (default) or the step outputs | PDFs (+ PNG copies) and value tables in `OUT_DIR` |

Quarto sources are in `quarto/`; the same code is in `notebooks/` as Jupyter notebooks (R in `%%R` cells via rpy2).
Both run from this folder (`config.R`, `R/`, `design/`).
Render one figure (from this folder): `OUT_DIR=/path/out REPRODUCE_PATH=saved_intermediate quarto render quarto/fig_1A.qmd`.
Without the quarto CLI: `Rscript -e 'knitr::purl("quarto/fig_1A.qmd", "fig_1A.R")'; Rscript fig_1A.R` (this is what `slurm/render_figures.sh` does).

## Panel → script

| panel | script | default input (saved intermediate) | output | expected match |
|---|---|---|---|---|
| Fig 1A | `fig_1A.qmd` | `ORIGINAL_SEURAT_OBJECT` (UMAP, `clusterName`, `clusterColor`) | `Fig1A_umap_clusters_by_timepoint.pdf` | same embedding and colours; labels placed automatically |
| Fig 1B | `fig_1B.qmd` | `ORIGINAL_SEURAT_OBJECT` (RNA data) | `Fig1B_dotplot_pregranulosa_proliferation.pdf`, `Fig1B_dotplot_values.tsv` | no original script; Seurat DotPlot definitions (scaled colour) |
| Supp 1A | `fig_S1A.qmd` | `ORIGINAL_SEURAT_OBJECT` | `SuppFig1A_feature_umaps.pdf` | same data; hand-drawn outlines not reproduced |
| Supp 1B | `fig_S1B.qmd` | `ORIGINAL_SUBCLUSTER_OBJECT` (UMAP, Phase) + `ORIGINAL_SEURAT_OBJECT` | `SuppFig1B_subcluster_umaps.pdf` | same embedding; outline as convex hull |
| Supp 1C | `fig_S1C.qmd` | `ORIGINAL_MARKER_TABLE` (genes) + `ORIGINAL_SEURAT_OBJECT` (averages) | `SuppFig1C_top10_marker_heatmap.pdf`, `SuppFig1C_values_log2_row_mean.tsv` | same 40 genes and values; block order differs |
| Supp 2B | `fig_S2B.qmd` | `ORIGINAL_SEURAT_OBJECT` | `SuppFig2B_violins.pdf`, `SuppFig2B_cells_expressing.tsv` | identical counts in titles |
| Fig 3C (scRNA-seq half) | `fig_3C_sc_values.qmd` | `ORIGINAL_SEURAT_OBJECT` | `Fig3C_scRNA_Gc1-4_by_timepoint_average_expression.tsv` (hand-off to the bulk workflow) | same definition as the 2026 heatmap |
| text numbers | `fig_text_numbers.qmd` | `ORIGINAL_SEURAT_OBJECT`, `CELLRANGER_DIR` metrics | `text_numbers.tsv` | 24,810 / 19,717 cells; Tnni3 in 11.6 % of Oo_1 |

## Original code and data (for reference)

| item | as run |
|---|---|
| main object | built 2021-10-12 with R 3.6.0, Seurat 3.1.5, uwot 0.1.10 and `biologicToolsSC::createNormSampleList` (commit b42c659); parameters read from the object's command log |
| expert annotation | `customClusterAnnotation.txt` (2021-10-12), keyed on `integrated_snn_res.0.3` (0–17) → `design/clusters.tsv` |
| Fig 1A, Supp 1A, Supp 2B | exported from the project's interactive single-cell viewer (biologic Shiny app; titles "Sample: all …", legend "Cluster Names") |
| Supp 1B | granulosa sub-clustering run 2022-04-04 (Seurat 3.1.5): counts of res-0.3 clusters 1, 2, 3, 8, 14 (= Gc_2, Gc_3, Gc_1, Gc_4, Gc_5; files `input_<sample>_C123814.txt`), same pipeline. An earlier run (2021-10-26, Seurat 4.0.2) on the same cells gives a slightly different layout and was not used |
| Supp 1C | GC-subset marker report, 2023-08-08 (`DGE_Marker_Analysis_GC_subset.Rmd`, heatmap `Top_10_Markers_Rel`; glmGamPoi 1.2.0) |
| Fig 3C | `DGE_Marker_Analysis_GC_subset_w_additional_heatmaps_03_2026.Rmd`, heatmap `p27KO_Resultst_Rel` (R 4.5.0, Seurat 5.4.0) |
| Fig 1B | no script found |

## Parameters and notes

1. **Reference:** CellRanger 3.0.2 with `mm10-3.0.0_GFP-tdT` (10x mm10-3.0.0 plus eGFP and tdTomato).
2. **QC filters:** cells kept with > 1,500 and < 10,000 detected genes and < 20 % mitochondrial reads. 24,810 → 19,717 cells (E18.5 8,210 → 5,827; PD4 7,587 → 6,240; PD7 9,013 → 7,650).
3. **Doublets:** DoubletFinder calls were added as annotation only; 1,488 cells called "Doublet" remain in the object.
4. **Integration:** the three samples were integrated (Seurat CCA anchors, 2,000 integration genes, dims 1:30, k.filter 200, k.weight 100).
5. **PCs:** 30 PCs for integration anchors, PCA, UMAP and neighbours. UMAP: uwot, cosine, 30 neighbours, min.dist 0.3, seed 42. Clusters: Louvain, resolution 0.3 → 18 clusters.
6. **Cell cycle:** S/G2M scores with Seurat's `cc.genes` in mouse case (Fam64a and Hn1 absent). The phase in the object (Supp 1B) is the score on the merged RNA assay after integration.
7. **Annotation file:** the cluster names and colours are those of `customClusterAnnotation.txt` (October 2021), keyed on `integrated_snn_res.0.3`. `clusterAnnotationEF29.3.21.txt` (March 2021) belongs to an earlier clustering and is not used.
8. **Supp 1B:** the sub-clustering contains the five Gc clusters (7,701 cells).
9. **Supp 1C:** rows are the top 10 DGE markers of each Gc cluster versus the other three (glmGamPoi, cells as replicates, |logFC| > 2 SD and padj < 0.05, ranked by average expression × logFC). The heatmap shows log2(average / row mean) per cluster × timepoint.
10. **Supp 2B:** violin plots of Seurat LogNormalize expression values (natural log) per cluster, as exported by the single-cell viewer.
11. **Fig 1B:** genes and display labels from `design/fig1B_genes.tsv`. The colour is the per-gene scaled average (z-score).
12. **Manual edits:** titles (E18.5/PND4/PND7), ovary drawings, red dashed outlines (Supp 1A) and the dashed outline in Supp 1B were added by hand.

## Recompute path: what changed with the software versions

Steps 01–02 reproduce the 2021 object from the CellRanger matrices: the same 19,717 cells (100 % of cell IDs), the same 2,000 integration genes and the same anchor numbers (9,889 / 4,934 / 5,881).
Three differences between Seurat 3.1.5 and Seurat 5.5 had to be handled to keep the published UMAP shape:

1. `IntegrateData` weights: Seurat ≥ 4 computes the anchor weights differently (approximate neighbours, unique anchor cells, a wider kernel).
   `R/functions.R` contains `FindWeights_seurat315()`, an R port of the 3.1.5 method, used during step 02 (`INTEGRATION_WEIGHTS = "seurat3"`; `"seurat5"` uses the installed version).
2. Tie order of the integration genes (8 of 2,000 positions) changes the irlba start vector in `RunPCA`; `design/integration_features_as_run.txt` gives the order stored in the original object (`FEATURE_ORDER_TXT`).
3. UMAP: the cells, PCA and clusters are reproduced exactly, but the published UMAP layout cannot be regenerated, not even with the original software.
   The 2021 call was `RunUMAP(reduction = "pca", dims = 1:30)`: uwot 0.1.10, cosine, 30 neighbours, min.dist 0.3, 200 epochs, seed 42, single thread.
   - With pinned uwot 0.1.10 in the R 4.5 image, the result is identical to uwot 0.2.4.
   - The approximate neighbour search (Annoy) gives a slightly different graph in the image (876,608 vs 880,746 edges in 2021).
   - The original R 3.6 / Seurat 3.1.5 installation, re-run today on the saved PCA, rebuilds the 2021 graph exactly but reaches only Procrustes r = 0.968.
   - Tiny floating-point differences (compiler, math library) are amplified by the stochastic optimisation.

   The published panels are therefore drawn from the saved embedding (`REPRODUCE_PATH=saved_intermediate`, default). The recompute path gives the same clusters on an equivalent but differently arranged UMAP (r = 0.85).

The quantitative comparison is in `docs/validation/validation_workflow_A_SC19235_scRNAseq.md`.
