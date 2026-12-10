#!/usr/bin/env bash
#SBATCH --job-name=pfa_figures
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
# Render the figure scripts of one workflow inside the apptainer image.
# The workflow folder is copied to $RUN_DIR first, so quarto's temporary files never touch the repo.
#   sbatch --export=ALL,REPO=$PWD,WF=workflow_B_RN18263_bulkRNAseq,RUN_DIR=/path/out,REPRO=saved_intermediate \
#          --output=/path/out/logs/%x.%j.out slurm/render_figures.sh
# REPRO=saved_intermediate (redraw from the original saved tables/objects) | recompute (uses WORK_DIR from steps 01-06)
# STEPS (optional): space-separated list of qmd files (in <WF>/quarto/) to run instead of fig_*.qmd, e.g. "01_qc_object_build.qmd 02_integration_clustering.qmd ..."
set -euo pipefail
. "$REPO/slurm/lib/preamble.sh"
WF=${WF:?}; RUN_DIR=${RUN_DIR:?}; REPRO=${REPRO:-saved_intermediate}
[ -e "$RUN_DIR/$WF/code" ] && { echo "$RUN_DIR/$WF/code exists - choose a new RUN_DIR"; exit 1; }
mkdir -p "$RUN_DIR/$WF/code" "$RUN_DIR/$WF/figures" "$RUN_DIR/$WF/work"
cp -r "$REPO/$WF/." "$RUN_DIR/$WF/code/"
cd "$RUN_DIR/$WF/code"
export OUT_DIR="$RUN_DIR/$WF/figures/" WORK_DIR="$RUN_DIR/$WF/work/" REPRODUCE_PATH="$REPRO" REPRO_MODE="$REPRO"
# code runs from the workflow folder (config.R, R/, design/ are there); sources are in quarto/
FILES=${STEPS:-$(cd quarto && ls fig_*.qmd)}
status=0
for f in $FILES; do
  echo "=== $(date +%T) rendering $f (mode $REPRO)"
  # Extract the R chunks (knitr::purl) and run them as a plain R script; independent of the quarto CLI.
  f="quarto/$(basename "$f")"; rf="${f%.qmd}.purl.R"
  if ! $SING Rscript -e "knitr::purl('$f', output = '$rf', documentation = 0, quiet = TRUE)" \
     || ! $SING Rscript "$rf"; then echo "FAILED: $f"; status=1; fi
done
echo "=== outputs"; ls -la "$OUT_DIR"
exit $status
