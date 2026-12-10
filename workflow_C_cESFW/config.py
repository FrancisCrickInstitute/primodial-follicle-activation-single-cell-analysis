"""config.py - single configuration for workflow_C_cESFW.
All original data are READ-ONLY inputs. Every output goes to OUT_DIR / WORK_DIR, outside the repo.
Override any path with an environment variable of the same name."""
import os


def _env(name, default):
    v = os.environ.get(name, "")
    return v if v else default


# ==== USER SETTINGS - adapt these paths to your system ===================================
# Each value can also be set as an environment variable of the same name.
# DATA_ROOT       folder that holds the input data (read-only)
# CELLRANGER_DIR  CellRanger 'count' output folders <CELLRANGER_DIR>/<limsID>/outs/filtered_feature_bc_matrix
#                 (FRO575A1 = PD7, FRO575A2 = PD4, FRO575A3 = E18.5; GEO GSE313647)
# SAVED_CESFW_DIR saved cESFW results of the original analysis (A. Radley, Nov 2023):
#                 Gunes_Stefan_Subset_AR_Metadata.csv (all 19,717 analysed cells) and
#                 Gunes_AR_Subset_AR_Metadata.csv (the 8,115 cells of Fig 1C)
# ORIG_H5AD       h5ad export of the original conventional-workflow Seurat object (<ORIGINAL_SEURAT_OBJECT>);
#                 only obs 'cellID' and 'clusterName' (expert labels) are read
DATA_ROOT       = _env("DATA_ROOT",       "/path/to/data")
CELLRANGER_DIR  = _env("CELLRANGER_DIR",  os.path.join(DATA_ROOT, "cellranger"))
SAVED_CESFW_DIR = _env("SAVED_CESFW_DIR", os.path.join(DATA_ROOT, "saved_cesfw"))
ORIG_H5AD       = _env("ORIG_H5AD",       os.path.join(DATA_ROOT, "original_objects/rll358B.h5ad"))
# ==== end of user settings (all other paths below are derived from these) ================

# ---- Original (read-only) saved intermediates ----------------------------------------
# UMAP_1/2 and Louvain 'seurat_clusters' of the cESFW embedding, timepoints and pseudotimes.
AR_FULL_META   = _env("AR_FULL_META",   os.path.join(SAVED_CESFW_DIR, "Gunes_Stefan_Subset_AR_Metadata.csv"))
AR_SUBSET_META = _env("AR_SUBSET_META", os.path.join(SAVED_CESFW_DIR, "Gunes_AR_Subset_AR_Metadata.csv"))

# ---- Repo-internal design / reference tables ------------------------------------------
DESIGN_DIR  = _env("DESIGN_DIR", "design")
SAMPLES_TSV = os.path.join(DESIGN_DIR, "samples.tsv")
LABELS_TSV  = os.path.join(DESIGN_DIR, "labels.tsv")
# Published Dataset S5 (ES-ranked genes per label), top 100 ranks, extracted from the Dataset S5 PDF pages
# with py/extract_dataset_s5.py. Used as the saved intermediate for Fig 1D and as the recompute reference.
DATASET_S5_TOP = _env("DATASET_S5_TOP", "reference_values/DatasetS5_ES_rank_top100.tsv")

# ---- A. Radley's cESFW feature-selection script (run by steps 02-03; see arthur_radley/README.md) ------------
# Cell list read by the script ('Figure1_Analysed_Metadata.csv'; recreated with py/make_figure1_metadata.py).
FIG1_METADATA = _env("FIG1_METADATA", os.path.join(DESIGN_DIR, "Figure1_Analysed_Metadata.csv"))
ARTHUR_SCRIPT = os.path.join("arthur_radley", "cESFW_feature_selection_workflow.py")
# Python that runs the script ("" = the python of the notebook kernel), e.g. the venv of env/requirements_cesfw_arthur.txt
CESFW_PYTHON  = _env("CESFW_PYTHON", "")

# ---- Outputs (never inside the source projects or the repo's tracked folders) -------------
OUT_DIR  = _env("OUT_DIR",  "output/figures/")   # figure PDFs (+ PNG)
WORK_DIR = _env("WORK_DIR", "output/work/")      # intermediates of the recompute steps 01-06
# Which input the fig_*.qmd use: "saved_intermediate" (saved AR embedding + Dataset S5; default)
# or "recompute" (WORK_DIR outputs of steps 01-06).
REPRODUCE_PATH = _env("REPRODUCE_PATH", "saved_intermediate")
CESFW_DIR = os.path.join(WORK_DIR, "cesfw_objects") + "/"

# ---- Analysis parameters AS RUN (published workflow; steps 02-03 take them from A. Radley's script itself) ----
MIN_CELLS_PER_GENE = 30     # keep genes detected (>0) in more than 30 cells
MIN_MINORITY_STATE = 30     # cESFW.Create_ESFW_Objects(Min_Minority_State_Cardinality = 30)
MIN_EDGES          = 20     # iterative filter: genes need > 20 significant (EP > 0) edges
TOP_N_GENES        = 6000   # top-ranked genes by normalised network feature weight
GENE_UMAP_NEIGHBOURS, GENE_UMAP_MIN_DIST, GENE_UMAP_SEED = 20, 0.1, 42
GENE_UMAP_X_MAX    = 8.0    # as run: keep genes with gene-UMAP x < 8 (layout-dependent; see README)
# ---- Not in the published code: chosen here, documented in README_workflow.md ------------
N_CORES      = int(_env("N_CORES", os.environ.get("SLURM_CPUS_PER_TASK", "8")))
CELL_SET     = _env("CELL_SET", "ar_subset")       # "ar_subset" (8,115 cells, as run) | "expert_EpGc" (8,858)
UMAP_VARIANTS = _env("UMAP_VARIANTS", "corr_scaled,corr_log2,seurat_like").split(",")
UMAP_DEFAULT = _env("UMAP_DEFAULT", "corr_scaled")  # variant used by the recompute figures
CELL_UMAP_SEED = 42
KMEANS_K, KMEANS_SEED = 14, 0
FIG1E_GENES = ["Nr5a2", "Inha", "Slc18a2", "Tnni3"]
FIG1D_LABELS = ["Gc_1", "Gc_2", "Gc_3", "Gc_4"]

# ---- Safety: refuse to write into the input data folders -----------------------------------
_PROTECTED = [os.path.realpath(p) for p in (DATA_ROOT, CELLRANGER_DIR, SAVED_CESFW_DIR, os.path.dirname(ORIG_H5AD))]


def _allowed_out(p):
    p = os.path.realpath(p)
    return not any(p == q or p.startswith(q + os.sep) for q in _PROTECTED)


assert _allowed_out(OUT_DIR) and _allowed_out(WORK_DIR), "OUT_DIR/WORK_DIR must not be inside the input data folders"
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(WORK_DIR, exist_ok=True)
