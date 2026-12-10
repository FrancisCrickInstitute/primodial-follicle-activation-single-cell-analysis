# workflow_B_RN18263_bulkRNAseq

Minimal, readable code supplement for the bulk RNA-seq panels: E18.5 *Cdkn1b*-/- (p27-/-) vs WT ovaries, n = 4 per group
(Fig 3B, Supp Fig 2A and Fig 3C; Fig 3C also reads the single-cell values written by workflow A).
It targets one environment: the apptainer image **R 4.5.0 + python 3.10** (`r450.python310.ubuntu.22.04`, see `../env/`), with packages listed in `packages.txt`.

The start point is the RSEM output as run (`<RSEM_DIR>/<sample>.genes.results`). Trimming, alignment and quantification are documented in `00_alignment/` but not re-run.
All inputs are read-only and set in `config.R` (or as environment variables of the same name).
Every output goes to `OUT_DIR` (figures and tables, default `output/figures/`) and `WORK_DIR` (intermediates, default `output/work/`).
`config.R` refuses to write into any input folder.

## Step graph

```
00_alignment (as run 2020, documentation only)
   Trim Galore 0.4.2 -> STAR 2.5.2a + RSEM 1.3.0 (GRCm38 release-89) -> <RSEM_DIR>/<sample>.genes.results   [read-only]
        │
01_import_rsem.qmd (design/samples.tsv) ──► WORK_DIR/01_rsem_expected_counts.tsv, 01_rsem_tpm.tsv
02_deseq2.qmd (design/comparisons.tsv, comp_2) ──► WORK_DIR/dge/comp_2.p27NULL_E185OC_vs_WT_E185OC.{dge,asrun_table}.tsv
        │                                                  ▲
        ▼                                                  │ REPRODUCE_PATH=recompute
fig_3B.qmd, fig_3C_handoff.qmd, fig_S2A.qmd ──► OUT_DIR/*.pdf, *.png, *.tsv
fig_3C.qmd (+ SC_FIG3C_TABLE from workflow_A .../fig_3C_sc_values.qmd) ──► OUT_DIR/Fig3C_heatmap_*.pdf
        ▲
        │ REPRODUCE_PATH=saved_intermediate (default)
original saved tables of the 2022 analysis (rll352B.result.table.txt, dfTPM.txt; read-only)
```

## Inputs and outputs per step

| step | inputs | outputs |
|---|---|---|
| 00_alignment | FASTQ (GEO GSE246098) | `<RSEM_DIR>/<sample>.genes.results` (exists; not re-run) |
| 01 | `RSEM_DIR`, `design/samples.tsv`; `COUNT_TABLE`, `TPM_TABLE` for a check only | `01_rsem_expected_counts.tsv`, `01_rsem_tpm.tsv` (51,912 genes × 22 libraries) |
| 02 | step-01 tables, `design/comparisons.tsv`, `GENE_TABLE_R89` | `dge/comp_2.*.dge.tsv` (all genes with padj), `dge/comp_2.*.asrun_table.tsv` (the as-run reporting table), `dge_summary.tsv`, `deseq2_parameters.json`, `deseq2_sessionInfo.txt`, normalised counts, `compare_recompute_vs_saved.tsv` |
| fig_3B | saved table (default) or `asrun_table.tsv` | `Fig3B_volcano_p27KO_vs_WT_E18.5.<path>.pdf/png`, companion MA plot |
| fig_3C_handoff | same | `Fig3C_input_E18.5_p27KO_vs_WT_DE_table.<path>.tsv` (gene, logFC, padj, p, status), `Fig3C_input_gene_selection.<path>.tsv` |
| fig_S2A | `TPM_TABLE` (default) or `01_rsem_tpm.tsv` | `SuppFig2A_TPM_barplots_E18.5.<path>.pdf/png`, `SuppFig2A_TPM_values.<path>.tsv` |

Quarto sources are in `quarto/`, the same code as Jupyter notebooks in `notebooks/` (R in rpy2 `%%R` cells); both run from this folder (`config.R`, `R/`, `design/`).
Without the quarto CLI: `../slurm/render_figures.sh` (knitr::purl + Rscript) and `../slurm/run_notebooks.sh` (nbconvert).
Recompute everything in one run: `STEPS="01_import_rsem.qmd 02_deseq2.qmd fig_3B.qmd fig_3C_handoff.qmd fig_S2A.qmd" REPRO=recompute`.

## Panel → script

| panel | script | default input (saved intermediate) | output | expected match |
|---|---|---|---|---|
| Fig 3B | `fig_3B.qmd` | `rll352B.result.table.txt`, comp_2 columns | `Fig3B_volcano_p27KO_vs_WT_E18.5.*.pdf` (+ companion MA) | exact data, colours, lines and labels; label positions approximate (ggrepel) |
| Fig 3C ('p27-/- FC' column, input only) | `fig_3C_handoff.qmd` | same | `Fig3C_input_*.tsv` | 25/25 up rows and 18/18 down rows in published order |
| Fig 3C (heatmap) | `fig_3C.qmd` | E18.5 DE table + `SC_FIG3C_TABLE` (workflow A, `fig_3C_sc_values.qmd`) | `Fig3C_heatmap_bulk_DEGs_on_scRNA_Gc1-4.pdf` | 43 rows (25 up / 18 down) in published order; values identical in both paths |
| Supp 2A | `fig_S2A.qmd` | `dfTPM.txt` | `SuppFig2A_TPM_barplots_E18.5.*.pdf` | same values; the published panel was drawn in another program (GraphPad-style) |

## Parameters and notes

1. **DESeq2 version:** the published table was made on 2022-10-10 with R 4.0.3 and DESeq2 1.30.1 (bioLOGIC, `biologicSeqTools2::DGEanalysis`). The 2019 analysis of the same data (not used for the published panels) gives 1,008 up / 625 down; Tnni3 logFC 1.82, padj 1.95e-43.
2. **Model:** `~ condition`, DESeq2 Wald test, `betaPrior = TRUE` (shrunken logFC), fitted on the 8 E18.5 libraries only (`normalizeAllSamplesTogether = FALSE`). No count filter. Genes with padj = NA are dropped.
3. **Reporting table:** the published counts and the volcano use the bioLOGIC result table, not the raw DESeq2 output. That table holds only genes with mean TPM > 1 over all 22 libraries of the combined run (16,137 genes). It has one row per human orthologue, so Icosl, Pmf1, Nbl1 and Hist2h2aa2 appear twice. "896 up / 520 down" are row counts; unique genes are 894 up / 518 down. DESeq2 and the BH correction ran on all 51,912 genes.
4. **DEGs:** padj < 0.05, any fold change. All cut-offs use padj (BH-adjusted p).
5. **Volcano colours:** red/blue = padj < 0.05 and |logFC| > 2·SD(logFC) (0.61; the dashed lines). The y axis is −log10(padj) (column `lg10p`). The 10 labels are the 5 largest and 5 smallest logFC values. Axis titles were edited after export.
6. **Fig 3C selection:** up = the 25 largest logFC among padj < 0.05; down = all genes with logFC < −1 and padj < 0.05 (23 genes); rows ordered by logFC. 18 of the 23 down genes are shown: Gm12366, Gm42576, Gm37376 and Slc2a4rg-ps are absent from the single-cell gene set and Hist2h2aa2 has zero expression in all Gc_1–Gc_4 cells (row mean 0), checked in `fig_3C.qmd`.
7. **Raw p value:** the saved table holds no raw p value. The DE handoff table recovers it from the Wald statistic, p = 2Φ(−|stat|).
8. **Supp 2A:** TPM values from the RSEM run. In the saved table they are rounded to 0.1, which is ≤ 0.05 different from the RSEM `TPM` column. One value (an E13.5 sample, not used here) is capped at 99,999.9.
9. **Processed data on GEO:** the count matrix in the GEO submission folder (`rll352.count.data.txt`) comes from the 2019 RSEM run. Its counts are about 1.9× those of the 2020 run (352A) used for the published panels (log-count r ≈ 0.985).
