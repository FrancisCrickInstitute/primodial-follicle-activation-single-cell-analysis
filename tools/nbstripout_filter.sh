#!/usr/bin/env sh
# git filter: strip outputs/figures/execution counts from Jupyter notebooks before they are committed.
# Used via .gitattributes (*.ipynb filter=nbstripout); configured with tools/setup_nbstripout.sh.
# Tries, in order: $NBSTRIPOUT_PYTHON or the project venv ($VENV), nbstripout on PATH, python3 -m nbstripout.
# Exits non-zero if none is available, so git (filter.nbstripout.required=true) refuses to commit unstripped notebooks.
# USER SETTING: python with nbstripout (set NBSTRIPOUT_PYTHON to override)
VENV_PY=${NBSTRIPOUT_PYTHON:-${VENV:-}/bin/python}
if "$VENV_PY" -m nbstripout --version >/dev/null 2>&1; then exec "$VENV_PY" -m nbstripout "$@"; fi
if command -v nbstripout >/dev/null 2>&1 && nbstripout --version >/dev/null 2>&1; then exec nbstripout "$@"; fi
if python3 -m nbstripout --version >/dev/null 2>&1; then exec python3 -m nbstripout "$@"; fi
echo "nbstripout not found: pip install nbstripout (or set NBSTRIPOUT_PYTHON)" >&2
exit 1
