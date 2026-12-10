# Validation: workflow_B_RN18263_bulkRNAseq (Fig 3B, Supp 2A, Fig 3C input)

Environment: apptainer `r450.python310.ubuntu.22.04.v3`, with R 4.5.0, DESeq2 1.48.2, ggplot2 4.0.3 and ggrepel (notebooks: python 3.10 venv with rpy2 and nbconvert).
Runs used `slurm/render_figures.sh` (purl + Rscript) and `slurm/run_notebooks.sh` (nbconvert).
Run root: `<VALIDATION_DIR>/B_bulk/`. Inputs were passed as environment variables (`RSEM_DIR`, `DGE_RESULT_TABLE`, `TPM_TABLE`, `COUNT_TABLE`, `REFERENCE_DATA_DIR`) by a submission script kept outside the repo.

Source of the published panels: the 2022-10-10 bioLOGIC analysis (R 4.0.3, DESeq2 1.30.1) of the 2020 RSEM run (internal projects 352B and 352A).
Its saved result table holds exactly the published numbers: 896 up / 520 down rows at padj < 0.05, and Tnni3 logFC 1.7048 with padj 1.06e-38.
The 2019 analysis of the same libraries does not match (1,008 up / 625 down; Tnni3 1.82, padj 1.95e-43).

## Jobs

| job | run dir | mode | result |
|---|---|---|---|
| 65985467 | `saved_run1` | saved_intermediate | OK (first version) |
| 65985468 | `recompute_run1` | recompute, steps 01–02 + figs | OK, but 534 instead of 520 down: the as-run reporting table (mean TPM > 1 universe, rows per orthologue) was not yet reproduced → fixed in step 02 |
| 65985582 / 65985583 | `saved_run2` / `recompute_run2` | both | OK; recompute 896 / 520 rows |
| 65985584 / 65985585 | – | notebooks | failed: kernelspec `single_cell_venv_310` points to a missing python → `run_notebooks.sh` now uses `--ExecutePreprocessor.kernel_name=${NB_KERNEL:-python3}` |
| 65985666–65985670 | – | all | failed at start: the genericised `slurm/lib/preamble.sh` needs `IMG`/`VENV` from the environment → added to the submission script |
| **65985697** | **`saved_run4`** | **saved_intermediate (render)** | **OK; validated run** |
| **65985698** | **`recompute_run4`** | **recompute 01–02 + figs (render)** | **OK; assessed below** |
| **65985699** | **`nb_saved_run4`** | **saved_intermediate (notebooks)** | **OK; output tables byte-identical to 65985697** |
| **65985700** | **`nb_recompute_run4`** | **recompute (all 5 notebooks)** | **OK; output tables byte-identical to 65985698** |
| 65985701, 65985790 | `compare/` | comparison images | OK (65985790: corrected crop of the published page) |

## Per-panel verdict

Side-by-side images (published | saved_intermediate | recompute): `compare/compare_B_Fig3B.png`, `compare/compare_B_SuppFig2A.png`.

| panel | saved_intermediate | recompute | details |
|---|---|---|---|
| Fig 3B | **reproduced** | **reproduced** | Same data (14,828 rows), colours (padj < 0.05 and \|logFC\| > 2·SD = 0.61: 350 up / 282 down coloured), dashed lines, axis range and the same 10 labels (Tnni3, Cdc20, Slfn9, Cdc6, H2-Q10; Cdkn1b, Rec8, Col6a5, Mmd2, Lgals4). Label positions differ (ggrepel). Axis titles drawn as published (they were hand-edited after export). A companion MA plot is also written. |
| Supp 2A | **reproduced** | **reproduced** | Same TPM values; means WT / p27-/-: Tnni3 40.35 / 120.17, Slfn9 3.88 / 15.97, Cdc20 36.23 / 112.85, Hsd17b1 1.43 / 6.57 (saved). The recompute (RSEM `TPM` column) differs by ≤ 0.05 because the saved table is rounded to 0.1. Bar style imitates the published GraphPad-style panel; no original plotting script exists. |
| Fig 3C (input only) | **reproduced** | **reproduced** | Rule: up = 25 largest logFC with padj < 0.05; down = logFC < −1 and padj < 0.05; ordered by logFC. 25/25 up rows identical in genes and order; all 18 published down rows found in order. Five more down genes (Hist2h2aa2, Gm12366, Gm42576, Gm37376, Slc2a4rg-ps) are not in the published heatmap; presumably they are absent from the scRNA-seq data (to confirm in the single-cell workflow). Heatmap itself: single-cell workflow. |

## Text values

| value | paper | saved table | recompute (DESeq2 1.48.2) |
|---|---|---|---|
| up / down at padj < 0.05 (rows of the as-run table) | 896 / 520 | 896 / 520 | 896 / 520 |
| up / down, unique genes | – | 894 / 518 | 894 / 518 |
| Tnni3 logFC, padj | 1.70, 1.06E-38 | 1.704781, 1.062622e-38 | 1.704781, 1.062622e-38 |
| up / down with \|logFC\| > 1, rows | – | 87 / 24 | 87 / 24 |

## Recompute (DESeq2 1.48.2 from the RSEM output, job 65985698)

- **Import:** 51,912 genes × 22 libraries. `round(expected_count)` equals the count matrix used in 2022 (max difference 0).
- **DESeq2:** comp_2, 8 E18.5 libraries, `~ condition`, Wald, `betaPrior = TRUE` (set explicitly; the default changed in DESeq2 1.16), no count filter. 15,693 genes have a padj.
- **As-run reporting table:** genes with mean TPM > 1 over all 22 libraries give the same 16,137-gene universe as the saved table (identical set). Expanding rows per HGNC orthologue (release-89) gives the same 16,183 rows.

| comparison | genes_saved | genes_recomp | common | pearson_logFC | max_abs_dlogFC | max_abs_dlog10padj | DEG up saved / recomp / overlap | DEG down saved / recomp / overlap |
|---|---|---|---|---|---|---|---|---|
| p27NULL_E185OC_vs_WT_E185OC | 14,783 | 14,783 (15,693 before the universe filter) | 14,783 | 1.000000 | 9.1e-08 | 1.5e-05 | 894 / 894 / 894 | 518 / 518 / 518 |

- **Fig 3C handoff:** the saved and recompute DE tables agree for all 14,783 genes (status identical; max \|Δ log10 p\| 1.5e-05). The gene selections are identical.

## Changes made in this validation loop

1. `02_deseq2.qmd` and `R/functions.R`: added the as-run reporting table (mean TPM > 1 universe; one row per orthologue). The recompute figures read this table.
2. `fig_3C_handoff.qmd`: one row per gene in the handoff tables; the selection deduplicates Hist2h2aa2.
3. `slurm/run_notebooks.sh` (shared): `--ExecutePreprocessor.kernel_name=${NB_KERNEL:-python3}` (minimal fix; the notebooks' kernelspec name is not installed on every system).
4. `config.R`: generic placeholders (`DATA_ROOT`, `RSEM_DIR`, `SAVED_TABLE_DIR`, `REFERENCE_DATA_DIR`). The safety check refuses writes into any input folder.
5. `00_alignment/`: site prefixes replaced by `<RSEM_PROJECT_DIR>` / `<REFERENCE_DIR>`.

## Open points

- The processed count matrix in the GEO submission folder comes from the 2019 RSEM run. Its counts are about 1.9× those of the 2020 run behind the panels (log-count r ≈ 0.985). Recomputing from that matrix will not give 896 / 520 exactly. Consider depositing the 2020 `genes.results`.


## Fig 3C heatmap (added by the lead, jobs 66000005 / 66000006)

`fig_3C.qmd` combines the E18.5 DE table of this workflow with the single-cell Gc_1–Gc_4 × timepoint averages
written by `workflow_A_SC19235_scRNAseq/quarto/fig_3C_sc_values.qmd` (`SC_FIG3C_TABLE`).

| run | mode | single-cell input | result |
|---|---|---|---|
| 66000005 | saved_intermediate | workflow A saved path | 43 rows (25 up, 18 down), published genes and order |
| 66000006 | recompute (steps 01, 02, fig_3C) | workflow A recompute path | 43 rows; heatmap value table byte-identical to the saved path |

- Rows not shown (5 of the 23 down genes): Gm12366, Gm42576, Gm37376, Slc2a4rg-ps (not in the single-cell gene set) and Hist2h2aa2 (zero in all Gc_1–Gc_4 cells; log2(0/0) undefined). This explains the 18 published down rows.
- Side-by-side with the published panel (`compare_Fig3C.png`): same rows, order, blocks and colour pattern in every cell. Differences: column-header boxes and the position of the "p27-/- FC" label were arranged by hand.
- **Verdict: reproduced.**
