#!/usr/bin/env bash
#SBATCH --job-name=pfa_notebooks
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
# Execute the Jupyter notebooks (rpy2 %%R cells) of one workflow inside the apptainer image.
# The workflow folder is copied to $RUN_DIR first; executed notebooks (with outputs) stay there,
# so nothing with figures/outputs is written into the repo.
#   sbatch --export=ALL,REPO=$PWD,WF=workflow_B_RN18263_bulkRNAseq,RUN_DIR=/path/out,NOTEBOOKS="fig_3B_volcano.ipynb" \
#          --output=/path/out/logs/%x.%j.out slurm/run_notebooks.sh
set -euo pipefail
. "$REPO/slurm/lib/preamble.sh"
WF=${WF:?}; RUN_DIR=${RUN_DIR:?}; REPRO=${REPRO:-saved_intermediate}
[ -e "$RUN_DIR/$WF/code" ] && { echo "$RUN_DIR/$WF/code exists - choose a new RUN_DIR"; exit 1; }
mkdir -p "$RUN_DIR/$WF/code" "$RUN_DIR/$WF/figures" "$RUN_DIR/$WF/work"
cp -r "$REPO/$WF/." "$RUN_DIR/$WF/code/"
[ -n "${NB_SRC:-}" ] && cp "$NB_SRC"/*.ipynb "$RUN_DIR/$WF/code/notebooks/"   # optional: notebooks staged elsewhere
cd "$RUN_DIR/$WF/code/notebooks"   # notebooks switch to the workflow folder in their setup cell
export OUT_DIR="$RUN_DIR/$WF/figures/" WORK_DIR="$RUN_DIR/$WF/work/" REPRODUCE_PATH="$REPRO" REPRO_MODE="$REPRO"
FILES=${NOTEBOOKS:-$(ls fig_*.ipynb)}   # names in <WF>/notebooks/
status=0
for f in $FILES; do
  echo "=== $(date +%T) executing $f (mode $REPRO)"
  if ! $SING bash -c "source $VENV/bin/activate && jupyter nbconvert --to notebook --execute \
        --ExecutePreprocessor.timeout=${NB_TIMEOUT:-3000} --ExecutePreprocessor.kernel_name=${NB_KERNEL:-python3} --output '${f%.ipynb}.executed.ipynb' '$f'"; then
     echo "FAILED: $f"; status=1; fi
done
echo "=== outputs"; ls -la "$OUT_DIR"
exit $status
