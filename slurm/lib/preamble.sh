#!/usr/bin/env bash
# Environment for running this repo inside the apptainer/singularity image
# r450.python310.ubuntu.22.04 (R 4.5.0 + python 3.10). Sourced by the job scripts in slurm/.
# How to obtain the image: env/README.md (Docker Hub: docker://boeings/r450.python310.ubuntu.22.04:2026.11).

REPO=${REPO:?set REPO to the repository root}
# ==== USER SETTINGS — adapt to your system (or export these variables before sbatch) =====
# IMG          the image (.sif) pulled or built as described in env/README.md
# RLIB_ROOT    R library with the analysis packages (env/install_r_packages.R); optional if installed in the image
# VENV         python venv created inside the image (env/README.md, section 3)
# SCRATCH      writable folder for caches and temporary files
# BIND_PATHS   comma-separated host paths to bind into the container (data, repo, run folders)
# MODULE_LOAD  optional command that makes apptainer/singularity available (e.g. "module load apptainer")
IMG=${IMG:?set IMG to the r450.python310.ubuntu.22.04 image (.sif), see env/README.md}
RLIB_ROOT=${RLIB_ROOT:-}
VENV=${VENV:?set VENV to the python venv created inside the image, see env/README.md}
SCRATCH=${SCRATCH:-$HOME/.cache/pfa}
BIND_PATHS=${BIND_PATHS:-$REPO}
MODULE_LOAD=${MODULE_LOAD:-}
# ==== end of user settings ===============================================================

[ -n "$MODULE_LOAD" ] && eval "$MODULE_LOAD"
CTR=$(command -v apptainer || command -v singularity) || { echo "apptainer/singularity not found (set MODULE_LOAD)"; exit 1; }

if [ -n "$RLIB_ROOT" ]; then
  # Pin the R library to the R-4.5 platform layout (batch jobs do not get renv's expansion).
  export R_LIBS_USER="$RLIB_ROOT/library/"
  export R_LIBS="$RLIB_ROOT/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu"
  export RENV_PATHS_CACHE="$RLIB_ROOT/cache"
fi

export XDG_CACHE_HOME="$SCRATCH/.cache" MPLCONFIGDIR="$SCRATCH/.mplconfig" NUMBA_CACHE_DIR="$SCRATCH/.numba_cache"
export TMPDIR="${TMPDIR:-$SCRATCH/.tmp}"
mkdir -p "$XDG_CACHE_HOME" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TMPDIR"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

# Bind every data/run location; if a filesystem is mounted under two names, bind both so the working directory resolves.
SING="$CTR exec --bind $BIND_PATHS $IMG"
export SING IMG VENV
