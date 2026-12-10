#!/usr/bin/env bash
#SBATCH --job-name=pfa_preflight
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Check that the apptainer image provides R 4.5, python 3.10 and every package the workflows need.
# Usage (from the repo root; add --account/--partition as required by your cluster): sbatch --export=ALL,REPO=$PWD --output=<logdir>/%x.%j.out slurm/preflight.sh
set -euo pipefail
. "$REPO/slurm/lib/preamble.sh"
echo "image: $IMG"
$SING bash -c 'command -v quarto && quarto --version || echo "quarto CLI not on PATH (figures are run via knitr::purl + Rscript)"'
$SING Rscript -e '
cat("R", as.character(getRversion()), "\n"); print(.libPaths())
pk <- c("Seurat","SeuratObject","uwot","Matrix","ggplot2","ggrepel","dplyr","tidyr","readr","readxl",
        "tibble","stringr","scales","future","knitr","rmarkdown","DESeq2","ComplexHeatmap","circlize",
        "patchwork","cowplot")
v <- sapply(pk, function(p) tryCatch(as.character(packageVersion(p)), error=function(e) NA))
print(data.frame(package=pk, version=v), row.names=FALSE)
if (any(is.na(v))) { cat("MISSING:", paste(pk[is.na(v)], collapse=", "), "\n"); quit(status=1) }
cat("R PREFLIGHT OK\n")'
$SING "$VENV/bin/python" - <<'PY'
import importlib
for m in ["numpy","pandas","scipy","sklearn","umap","matplotlib","anndata","scanpy","rpy2","nbconvert","nbstripout","cESFW"]:
    try:
        mod = importlib.import_module(m); print(f"{m:<12}", getattr(mod, "__version__", "?"))
    except Exception as e:
        print(f"{m:<12} MISSING ({type(e).__name__})")
PY
