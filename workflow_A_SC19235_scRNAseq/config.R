## config.R — single configuration for workflow_A_SC19235_scRNAseq
## All original data are READ-ONLY inputs. Every output goes to OUT_DIR / WORK_DIR, outside the input folders.
## Override any path with an environment variable of the same name.

.env <- function(name, default) { v <- Sys.getenv(name, ""); if (nzchar(v)) v else default }

## ==== USER SETTINGS — adapt these paths to your system =====================================
## Each value can also be set as an environment variable of the same name.
## DATA_ROOT        folder that holds the input data (read-only)
## CELLRANGER_DIR   CellRanger output, one folder per library: <CELLRANGER_DIR>/<limsID>/outs/filtered_feature_bc_matrix
##                  (FRO575A1 = PD7, FRO575A2 = PD4, FRO575A3 = E18.5; GEO GSE313647)
## ORIGINAL_SEURAT_OBJECT      saved original object (save(OsC), Seurat 3.1.5, 19,717 cells): embedding, clusters, annotation
## ORIGINAL_SUBCLUSTER_OBJECT  saved granulosa sub-clustering object (save(OsC), Seurat 3.1.5, 7,701 cells; Supp Fig 1B)
## ORIGINAL_MARKER_TABLE       saved GC-subset marker table (rll358B.DGE.long.marker.table.M1.xlsx; Supp Fig 1C genes)
DATA_ROOT                  <- .env("DATA_ROOT",                  "/path/to/data")
CELLRANGER_DIR             <- .env("CELLRANGER_DIR",             file.path(DATA_ROOT, "cellranger"))
ORIGINAL_SEURAT_OBJECT     <- .env("ORIGINAL_SEURAT_OBJECT",     file.path(DATA_ROOT, "saved_objects/rll358B.Seurat.Robj"))
ORIGINAL_SUBCLUSTER_OBJECT <- .env("ORIGINAL_SUBCLUSTER_OBJECT", file.path(DATA_ROOT, "saved_objects/GCsubclusteringRLL358B.Seurat.Robj"))
ORIGINAL_MARKER_TABLE      <- .env("ORIGINAL_MARKER_TABLE",      file.path(DATA_ROOT, "saved_tables/rll358B.DGE.long.marker.table.M1.xlsx"))
## ==== end of user settings ==================================================================

## ---- Repo-internal design tables (imported, never re-derived) ----------------
DESIGN_DIR      <- .env("DESIGN_DIR", "design")
SAMPLES_TSV     <- file.path(DESIGN_DIR, "samples.tsv")        # libraries, QC cut-offs, sample colours
CLUSTERS_TSV    <- file.path(DESIGN_DIR, "clusters.tsv")       # expert annotation as run (2021-10-12)
CC_GENES_TSV    <- file.path(DESIGN_DIR, "cell_cycle_genes.tsv")

## ---- Outputs ---------------------------------------------------------------
OUT_DIR  <- .env("OUT_DIR",  "output/figures/")   # figure PDFs (+ PNG copies) and small tables
WORK_DIR <- .env("WORK_DIR", "output/work/")      # intermediates of the numbered steps (recompute path)
## "saved_intermediate" (default): redraw the published panels from the original saved objects/tables
## "recompute": use the WORK_DIR outputs of steps 01-05 (re-analysis from the CellRanger matrices)
REPRODUCE_PATH <- .env("REPRODUCE_PATH", "saved_intermediate")
stopifnot(REPRODUCE_PATH %in% c("saved_intermediate", "recompute"))

## ---- Analysis parameters AS RUN (2021-10-12, Seurat 3.1.5; read from the object's command log) ----
N_TOP_GENES     <- 2000    # FindVariableFeatures (vst) per sample; also the number of integration features
N_PCS           <- 30      # anchors, IntegrateData, PCA, UMAP, neighbours
K_FILTER        <- 200     # FindIntegrationAnchors
K_WEIGHT        <- 100     # IntegrateData (Seurat default; the later B.3 module passes k.filter, which was not used here)
NN_METHOD       <- "rann"  # exact neighbour search, Seurat 3 default (Seurat 5 default is annoy)
## Integration weights: "seurat3" = the Seurat 3.1.5 FindWeights used for the published object (default; R port in
## R/functions.R); "seurat5" = the FindWeights of the installed Seurat (changes the UMAP layout, see README_workflow.md)
INTEGRATION_WEIGHTS <- .env("INTEGRATION_WEIGHTS", "seurat3")
## Order of the 2,000 integration genes as stored in the original object (tie order of SelectIntegrationFeatures);
## set to "" to use the order computed by the installed Seurat
FEATURE_ORDER_TXT <- .env("FEATURE_ORDER_TXT", file.path("design", "integration_features_as_run.txt"))
CLUSTER_RES     <- 0.3     # Louvain (algorithm 1, random.seed 0)
UMAP_SEED       <- 42      # RunUMAP seed.use (uwot, cosine, 30 neighbours, min.dist 0.3)
PCA_SEED        <- 42
## Order in which IntegrateData merged the samples (Seurat sample.tree, as logged): 1+2, then 3
SAMPLE_TREE_MAIN <- matrix(c(-1, 1, -2, -3), nrow = 2)
SAMPLE_TREE_SUB  <- matrix(c(-3, 1, -2, -1), nrow = 2)   # sub-clustering (E185, PD4, PD7): 3+2, then 1
GC_SUBCLUSTER_CLUSTERS <- c("Gc_1", "Gc_2", "Gc_3", "Gc_4", "Gc_5")   # res-0.3 clusters 3,1,2,8,14 ("C123814")
GC_MARKER_CLUSTERS     <- c("Gc_1", "Gc_2", "Gc_3", "Gc_4")           # Supp Fig 1C / Fig 3C
RANDOM_SEED     <- 42

## ---- Safety: refuse to write next to the read-only inputs -----------------------------
## PROTECTED_DIRS (optional, ":"-separated): further folders that must never receive output (e.g. the original project folders)
.inputs <- unique(c(CELLRANGER_DIR, dirname(ORIGINAL_SEURAT_OBJECT), dirname(ORIGINAL_SUBCLUSTER_OBJECT), dirname(ORIGINAL_MARKER_TABLE),
                    strsplit(.env("PROTECTED_DIRS", ""), ":")[[1]]))
.inputs <- .inputs[nzchar(.inputs)]
.allowed_out <- function(p) {
  p <- normalizePath(p, mustWork = FALSE)
  !any(vapply(.inputs, function(i) startsWith(p, normalizePath(i, mustWork = FALSE)), logical(1)))
}
stopifnot("OUT_DIR is inside an input folder" = .allowed_out(OUT_DIR),
          "WORK_DIR is inside an input folder" = .allowed_out(WORK_DIR))
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)
## Plain Rscript (purl) runs have no display: send on-screen prints to a null device
if (!interactive() && !isTRUE(getOption("knitr.in.progress"))) grDevices::pdf(NULL)
