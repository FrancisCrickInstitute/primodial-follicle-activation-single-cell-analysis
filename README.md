# primodial-follicle-activation-single-cell-analysis — sequencing code supplement

Code supplement for the single-cell and bulk RNA-seq panels of
**Taylor, Frost et al., "Pregranulosa cells engage a distinct transcriptional programme prior to cell-cycle dependent primordial follicle activation"** (Molecular Human Reproduction; bioRxiv [10.1101/2022.10.24.513438](https://doi.org/10.1101/2022.10.24.513438); add the final citation and DOI on publication).

Every script reproduces one published panel (or a small group of panels that share data). Each step is a short Quarto file (`<workflow>/quarto/*.qmd`) with a matching Jupyter notebook (`<workflow>/notebooks/*.ipynb`; R code in rpy2 `%%R` cells for workflows A and B, python for workflow C). Both run from the workflow folder, which holds the shared `config.R` / `config.py`, functions and `design/` tables. All panels were re-run and checked against the published figures inside the apptainer image **`r450.python310.ubuntu.22.04`** (R 4.5.0, python 3.10). Results are in [`docs/validation/`](docs/validation/).

## Workflows

```
CellRanger 3.0.2 (3 libraries: E18.5, PD4, PD7)              RSEM 1.3.0 / STAR 2.5.2a (22 libraries)
SC19235, wild-type ovaries, GEO GSE313647                     RN18263, Cdkn1b-/- vs WT ovaries, GEO GSE246098
        │                                    │                         │
workflow_A_SC19235_scRNAseq/        workflow_C_cESFW/           workflow_B_RN18263_bulkRNAseq/
  01 QC + object build                01 load counts               01 import RSEM gene results
  02 CCA integration, PCA, UMAP,      02 A. Radley's cESFW script  02 DESeq2 (E18.5, as run)
     clustering (res 0.3)             03 cESFW gene set                  │
  03 import expert annotation         04 cell UMAP                       ├─► Fig 3B    volcano, Cdkn1b-/- vs WT E18.5
  04 granulosa sub-clustering         05 k-means labels                  ├─► Supp 2A   TPM bar plots
  05 Gc marker DGE (glmGamPoi)        06 entropy-sort ranking            └─► Fig 3C    bulk DEGs on scRNA-seq Gc_1–Gc_4
        │                                    │                                         (reads workflow A fig_3C_sc_values)
        ├─► Fig 1A   UMAP by timepoint       ├─► Fig 1C  cESFW UMAP, cell-type labels
        ├─► Fig 1B   marker dot plot         ├─► Fig 1D  top-10 ES genes heatmap
        ├─► Supp 1A  marker feature UMAPs    └─► Fig 1E  Nr5a2 / Inha / Slc18a2 / Tnni3 on cESFW UMAP
        ├─► Supp 1B  sub-cluster UMAP (timepoint, cell-cycle phase)
        ├─► Supp 1C  top-10 marker heatmap
        ├─► Supp 2B  violin plots
        └─► Fig 3C   single-cell values (hand-off to workflow B)
```

Steps 02-03 of workflow C run the cESFW feature-selection script **written by Arthur Radley** (The Francis Crick Institute;
[aradley/Taylor_Pregranulosa_Cells](https://github.com/aradley/Taylor_Pregranulosa_Cells), commit `7bcb81a`), included in
[`workflow_C_cESFW/arthur_radley/`](workflow_C_cESFW/arthur_radley/README.md) with minimal, documented changes
for paths and headless running. It uses the cESFW package (Radley, Boeing & Smith 2024, *Development* 151, dev202832).

Folder layout of each workflow: `quarto/` (Quarto sources and `_quarto.yml` book), `notebooks/` (the same code as Jupyter notebooks), shared `config.*`, `R/` or `py/`, `design/`, `00_cellranger/` or `00_alignment/` (processing as run, documentation only) and `README_workflow.md`. The repository also has `env/` (container and package set-up), `slurm/` (batch runners), `tools/` (nbstripout filter) and `docs/` (panel index, validation reports).

The full panel → script → validation table is [`docs/panel_index.csv`](docs/panel_index.csv). Imaging panels (Fig 2A/B, 3A, 3D) are listed in [`docs/panels_not_in_repo.md`](docs/panels_not_in_repo.md).

## Two ways to run every figure

| switch | value | what happens |
|---|---|---|
| `REPRODUCE_PATH` | `saved_intermediate` (default) | Redraws the panel from the original saved analysis results (embeddings, expert annotation, result tables). This reproduces the published panels, including the published UMAP layouts. |
| | `recompute` | Uses the objects and tables written by the numbered analysis steps (`01_…` → `0N_…`), i.e. the full analysis from the CellRanger / RSEM output. |

Validation of the recompute path (details in `docs/validation/`):

- **scRNA-seq (A):** QC gives the same 19,717 cells (100 % matched), the same PCA (Procrustes r > 0.9999999) and the same 18 clusters (ARI 1.000); marker DGE, violin-plot and Fig 3C values are identical. The full-dataset UMAP layout is **not** bit-reproducible (Procrustes r = 0.848). Even the original software (R 3.6.0, Seurat 3.1.5, uwot 0.1.10) on the original PCA gives r = 0.968, because the approximate nearest-neighbour graph and the optimisation are numerically chaotic. The published layout is therefore taken from the saved embedding (default path). The granulosa sub-cluster UMAP reproduces (r = 0.998).
- **cESFW (C):** A. Radley's feature-selection script recomputes the cESFW gene weights from the counts (17,328 ranked features, as in Dataset S5; 4,532 selected genes). The cell UMAP settings, the k-means seed and the hand assignment of the 14 k-means clusters to cell-type labels were not recorded, so the recomputed embedding has the published topology but not the exact layout, and the top-10 entropy-sort genes overlap partly (Gc_1 7/10, Gc_2 3/10, Gc_3 7/10, Gc_4 5/10; full-rank Spearman 0.92–0.98 with Dataset S5).
- **Bulk (B):** DESeq2 1.48.2 reproduces the published table exactly (896 up / 520 down at padj < 0.05; Tnni3 log2FC 1.70, padj 1.06 × 10⁻³⁸; log2FC r = 1, max |Δ| 9 × 10⁻⁸).

Inputs are set in the **USER SETTINGS** block at the top of each workflow's `config.R` / `config.py` (`DATA_ROOT` and the individual input files); every other path is derived from these. All values can also be given as environment variables. Inputs are read-only. Outputs go to `OUT_DIR` / `WORK_DIR` (default `output/`, git-ignored).

## Running

**Environment.** Pull the validated image from Docker Hub (`docker://boeings/r450.python310.ubuntu.22.04:2026.11`) or build it from [`env/r450.python310.ubuntu.22.04.v3.def`](env/r450.python310.ubuntu.22.04.v3.def). [`env/README.md`](env/README.md) explains how to get the image, install the R packages (`env/install_r_packages.R`) and create the python venv (`env/requirements_python.txt`, including the pinned cESFW commit).
Validated with R 4.5.0, Seurat 5.5.0, SeuratObject 5.4.0, uwot 0.2.4, glmGamPoi, DESeq2 1.48.2, ComplexHeatmap 2.24.1, ggplot2 4.0.3 and, for workflow C, python 3.10 with cESFW (commit `2a0efa6`), numpy 1.26.4, scikit-learn 1.5.2 and umap-learn 0.5.7. Package lists are in each workflow's `packages.txt`.

**Interactively.** Open a notebook from `<workflow>/notebooks/` in Jupyter inside the container. The first cells check the environment, initialise rpy2 and set the parameters.

**On a Slurm cluster.** Set `IMG`, `VENV`, `RLIB_ROOT` (if used) and `BIND_PATHS` in [`slurm/lib/preamble.sh`](slurm/lib/preamble.sh) or export them, export the input paths of the workflow's `config.*`, and run from the repo root (add `--account` / `--partition` as your cluster requires):

```bash
# figures via the Quarto sources (knitr::purl + Rscript; no quarto CLI needed) — workflows A and B
sbatch --export=ALL,REPO=$PWD,WF=workflow_A_SC19235_scRNAseq,RUN_DIR=/path/to/new_run,REPRO=saved_intermediate \
       --output=/path/to/logs/%x.%j.out slurm/render_figures.sh
# figures via the Jupyter notebooks — all workflows (workflow C: set VENV and NB_KERNEL to the cESFW venv kernel)
sbatch --export=ALL,REPO=$PWD,WF=workflow_C_cESFW,RUN_DIR=/path/to/new_run \
       --output=/path/to/logs/%x.%j.out slurm/run_notebooks.sh
# full recompute: STEPS="01_….qmd 02_….qmd … fig_….qmd" REPRO=recompute
# resources used for validation: workflow A ~200 GB RAM; workflow C step 02 64 cores, ~100 GB, ~70 min
```

Both runners copy the workflow folder into `RUN_DIR` first, so executed notebooks and rendered output never end up in the repository. `slurm/preflight.sh` checks the container's R and python packages. Fig 3C needs workflow A's `fig_3C_sc_values` output; point `SC_FIG3C_TABLE` to it when rendering workflow B.

## Notebooks and git

Notebooks are committed **without outputs** (code only). `.gitattributes` routes `*.ipynb` through an [nbstripout](https://github.com/kynan/nbstripout) filter. After cloning, run once:

```bash
sh tools/setup_nbstripout.sh     # needs nbstripout (pip install nbstripout) in the venv ($VENV), on PATH or as python3 -m
```

## Raw data and processing

| dataset | libraries | processing | reference | GEO |
|---|---|---|---|---|
| SC19235, scRNA-seq of wild-type ovaries at E18.5, PD4 and PD7 (somatic-enriched; 10x Chromium 3′ v3.1) | FRO575A3 (E18.5), FRO575A2 (PD4), FRO575A1 (PD7) | CellRanger 3.0.2 `count` | mm10-3.0.0 with eGFP and tdTomato | GSE313647 |
| RN18263, bulk RNA-seq of Cdkn1b-/- and WT ovaries at E13.5, E18.5 and PD8 (n = 3–4 per group) | FRO238A9–A32 | Trim Galore 0.4.2, STAR 2.5.2a + RSEM 1.3.0 | Ensembl GRCm38 release 89 | GSE246098 |

The exact commands used are in `workflow_A_SC19235_scRNAseq/00_cellranger/` and `workflow_B_RN18263_bulkRNAseq/00_alignment/`. Cell-type annotation was done by domain experts and is imported from `design/clusters.tsv`, not re-derived.

## Parameters as run

The scripts reproduce the analysis exactly as it was run. All parameters are set in each workflow's config file (`config.R` or `config.py`) and are documented in its `README_workflow.md`; comments marked `# As run:` in the code describe specific choices.

## Licence

See [LICENSE](LICENSE). The licence does not cover `workflow_C_cESFW/arthur_radley/` (A. Radley's script; copyright remains with the author, see its README).
