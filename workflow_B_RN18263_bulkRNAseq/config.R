## config.R — single configuration for workflow_B_RN18263_bulkRNAseq
## All original data are READ-ONLY inputs. Every output goes to OUT_DIR / WORK_DIR, outside the inputs.
## Every path can be set with an environment variable of the same name.

.env <- function(name, default) { v <- Sys.getenv(name, ""); if (nzchar(v)) v else default }

## ==== USER SETTINGS — adapt these paths to your system (or export them before running) ===
## DATA_ROOT          folder holding the inputs below (read-only)
## RSEM_DIR           RSEM 1.3.0 output: <sample>.genes.results for the 22 libraries (GEO GSE246098 holds the
##                    FASTQ files and processed data; sample names as in design/samples.tsv)
## SAVED_TABLE_DIR    original saved tables of the 2022 analysis (redraw path 'saved_intermediate')
## REFERENCE_DATA_DIR Ensembl release-89 mouse gene annotation table (ENSMUSG, mgi_symbol, hgnc_symbol)
DATA_ROOT          <- .env("DATA_ROOT",          "/path/to/data")
RSEM_DIR           <- .env("RSEM_DIR",           file.path(DATA_ROOT, "rsem"))
SAVED_TABLE_DIR    <- .env("SAVED_TABLE_DIR",    file.path(DATA_ROOT, "saved_tables"))
REFERENCE_DATA_DIR <- .env("REFERENCE_DATA_DIR", file.path(DATA_ROOT, "reference"))
## ==== end of user settings (all other paths below are derived from these) ===============

## ---- Original saved intermediates (used by the 'saved_intermediate' path) ------
## Result table of the 2022 analysis (R 4.0.3, DESeq2 1.30.1). Columns *_p27NULL_E185OC_vs_WT_E185OC
## (comp_2) are the published E18.5 results (896 up / 520 down rows at padj < 0.05; Tnni3 logFC 1.70).
DGE_RESULT_TABLE <- .env("DGE_RESULT_TABLE", file.path(SAVED_TABLE_DIR, "rll352B.result.table.txt"))
## TPM table loaded into that analysis (16,137 genes with mean TPM > 1; values rounded to 0.1)
TPM_TABLE        <- .env("TPM_TABLE",        file.path(SAVED_TABLE_DIR, "dfTPM.txt"))
## Rounded RSEM expected counts as used by DESeq2 in 2022 (51,912 genes x 22 libraries); used for a check in step 01
COUNT_TABLE      <- .env("COUNT_TABLE",      file.path(SAVED_TABLE_DIR, "rsem.count.txt"))
## Gene annotation (Ensembl release 89): ENSMUSG -> MGI symbol (+ HGNC orthologue, which defines the as-run rows)
GENE_TABLE_R89   <- .env("GENE_TABLE_R89",
  file.path(REFERENCE_DATA_DIR, "20171206.release-89.mm.ENSMUSG.mgi.entrez.uniprot.description.hgnc.table.txt"))

## ---- Repo-internal design tables ----------------------------------------------
DESIGN_DIR      <- .env("DESIGN_DIR", "design")
SAMPLES_TSV     <- file.path(DESIGN_DIR, "samples.tsv")       # sample sheet as run
COMPARISONS_TSV <- file.path(DESIGN_DIR, "comparisons.tsv")   # model table as run

## ---- Fig 3C: single-cell values from workflow A ---------------------------------
## Written by workflow_A_SC19235_scRNAseq/quarto/fig_3C_sc_values.qmd (per-gene Seurat AverageExpression of
## Gc_1-Gc_4 x timepoint and log2(value / row mean)). Default: workflow A's output folder in this repository.
SC_FIG3C_TABLE <- .env("SC_FIG3C_TABLE",
  file.path("..", "workflow_A_SC19235_scRNAseq", "output", "figures", "Fig3C_scRNA_Gc1-4_by_timepoint_average_expression.tsv"))
SC_CLUSTERS_TSV <- file.path(DESIGN_DIR, "fig3C_sc_clusters.tsv")   # Gc_1-Gc_4 colours (expert annotation)

## ---- Outputs (never inside the input folders or the repo's tracked folders) ---
OUT_DIR  <- .env("OUT_DIR",  "output/figures/")   # figure PDFs/PNGs and handoff tables
WORK_DIR <- .env("WORK_DIR", "output/work/")      # intermediates of the recompute path (steps 01-02)
## "saved_intermediate" (default): redraw the published panels from the original saved tables
## "recompute": use WORK_DIR outputs of steps 01-02 (DESeq2 re-run from the RSEM output)
REPRODUCE_PATH <- .env("REPRODUCE_PATH", "saved_intermediate")

## ---- Analysis parameters AS RUN (2022 bioLOGIC DGEanalysis) -------------------
COMPARISON   <- "comp_2"                        # p27NULL_E185OC_vs_WT_E185OC
CONTRAST_TAG <- "p27NULL_E185OC_vs_WT_E185OC"
BETA_PRIOR   <- TRUE     # model table: betaPrior "TRUE" (explicit; DESeq2 >= 1.16 defaults to FALSE)
COUNT_FILTER <- 0        # As run: no count filter before DESeq(); only DESeq2's independent filtering
PADJ_CUT     <- 0.05     # DEG rule used for the text numbers (896 / 520): padj < 0.05, any logFC
SD_CUT       <- 2        # volcano/MA colour and dashed lines: |logFC| > 2 * SD(logFC) (bioLOGIC default)
N_LABEL      <- 5        # volcano labels: top 5 and bottom 5 genes by logFC (as run)
RANDOM_SEED  <- 42       # ggrepel seed (original seed unknown)

## Safety: refuse to write into any input folder (RSEM_DIR, SAVED_TABLE_DIR, REFERENCE_DATA_DIR and the
## folders of the individual input files).
.inputs <- unique(normalizePath(c(RSEM_DIR, SAVED_TABLE_DIR, REFERENCE_DATA_DIR, dirname(DGE_RESULT_TABLE),
                                  dirname(TPM_TABLE), dirname(COUNT_TABLE), dirname(GENE_TABLE_R89)), mustWork = FALSE))
.allowed_out <- function(p) {
  p <- normalizePath(p, mustWork = FALSE)
  !any(vapply(.inputs, function(i) identical(p, i) || startsWith(p, paste0(i, "/")), logical(1)))
}
stopifnot("OUT_DIR is inside an input folder" = .allowed_out(OUT_DIR),
          "WORK_DIR is inside an input folder" = .allowed_out(WORK_DIR))
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)
## Plain Rscript (purl) runs have no display: send on-screen prints to a null device
if (!interactive() && !isTRUE(getOption("knitr.in.progress"))) grDevices::pdf(NULL)
