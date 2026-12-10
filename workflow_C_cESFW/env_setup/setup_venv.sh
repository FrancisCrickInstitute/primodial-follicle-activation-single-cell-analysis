#!/usr/bin/env bash
#SBATCH --job-name=pfaC_venv
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Build the python venv for workflow_C_cESFW inside the apptainer image (uses the image python 3.10).
#   sbatch --export=ALL,REPO=$PWD,PFA_VENV=/path/to/pfa_cesfw_venv_310 workflow_C_cESFW/env_setup/setup_venv.sh
# (IMG, BIND_PATHS etc. as for slurm/lib/preamble.sh.)
# cESFW has no release; it is installed from GitHub at a pinned commit with --no-deps, because its requirements.txt pins
# numpy 1.23.5 / pandas 1.5.3 / scipy 1.10.1. Its two extra dependencies (multiprocess, p_tqdm) are installed next to a pinned
# numerical stack (the image python has none). The versions are those of ../../env/requirements_python.txt.
set -euo pipefail
. "$REPO/slurm/lib/preamble.sh"
export PYTHONNOUSERSITE=1; unset PYTHONPATH      # isolate from user site-packages (~/.local) and PYTHONPATH
PFA_VENV=${PFA_VENV:?}
CESFW_COMMIT=2a0efa63413ea096a197f7212ae4eae752c9a38b   # aradley/cESFW, 2024-08-13
CESFW_SRC=${CESFW_SRC:-git+https://github.com/aradley/cESFW.git@$CESFW_COMMIT}
$SING bash -c "
set -e
python3.10 --version
[ -d '$PFA_VENV' ] || python3.10 -m venv --system-site-packages '$PFA_VENV'
source '$PFA_VENV/bin/activate'
python -m pip install --upgrade pip
python -m pip install --no-deps '$CESFW_SRC'
python -m pip install -r '$REPO/env/requirements_python.txt'
python -m ipykernel install --prefix '$PFA_VENV' --name pfa_cesfw_venv_310 --display-name 'pfa_cesfw_venv_310 (Python 3.10)'
python -m pip freeze > '$PFA_VENV/pip_freeze.txt'
"
# venv-local launchers: make 'jupyter' and 'jupyter nbconvert' use this venv's python, even if another
# jupyter (e.g. in ~/.local/bin) is on PATH
cat > "$PFA_VENV/bin/jupyter" <<'EOS'
#!/bin/sh
exec "$(dirname "$0")/python" -m jupyter "$@"
EOS
cat > "$PFA_VENV/bin/jupyter-nbconvert" <<'EOS'
#!/bin/sh
exec "$(dirname "$0")/python" -m nbconvert "$@"
EOS
chmod +x "$PFA_VENV/bin/jupyter" "$PFA_VENV/bin/jupyter-nbconvert"
$SING bash -c "source '$PFA_VENV/bin/activate' && python -c 'import cESFW, umap, sklearn, numpy, pandas, scipy, matplotlib; print(\"OK numpy\", numpy.__version__, \"umap\", umap.__version__)' && jupyter nbconvert --version && ls '$PFA_VENV/share/jupyter/kernels'"
