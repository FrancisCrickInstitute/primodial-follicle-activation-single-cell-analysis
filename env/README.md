# Computing environment

Every panel in this repository was re-run inside one container image, **`r450.python310.ubuntu.22.04`**
(R 4.5.0 and Python 3.10 on Ubuntu 22.04). The definition file is copied verbatim in
[`r450.python310.ubuntu.22.04.v3.def`](r450.python310.ubuntu.22.04.v3.def)
(upstream: [decusInLabore/singularityInstance](https://github.com/decusInLabore/singularityInstance/blob/main/definition_files/r450.python310.ubuntu.22.04.def)).

| item | value |
|---|---|
| base | `ubuntu:22.04` (docker bootstrap) |
| R | 4.5.0, built from source with shared library (for rpy2) |
| Python | 3.10, with rpy2, Jupyter Lab, nbconvert |
| other | renv, IRkernel, Miniconda |
| validated image (`.sif`) | SHA-256 `a1cf25cbd0069c07bd4aebce2f32d6489f2fe1e627370ef04d76a70a0e01b9b0` |
| Docker Hub | [`boeings/r450.python310.ubuntu.22.04`](https://hub.docker.com/r/boeings/r450.python310.ubuntu.22.04), tag `2026.11` (= `latest`), digest `sha256:224110de13b8c71294e0c37d544dd55e982d7187ce8a953ad952a9fdb59b1b2c` |
| definition file | SHA-256 `333ab2ab023d41921bf1e6bdd5e6456227f2b3cd04853e49a30febb419e2ea55` |

The Docker Hub image `2026.11` is the unchanged file system of the validated `.sif` (one OCI layer, linux/amd64, 4.7 GB).

## 1. Get the image

**Option A: pull from Docker Hub (recommended).**

```bash
# Apptainer (Singularity 3.x: replace 'apptainer' by 'singularity')
apptainer pull r450.python310.ubuntu.22.04_2026.11.sif docker://boeings/r450.python310.ubuntu.22.04:2026.11
# pin the exact validated image by digest:
apptainer pull r450.python310.ubuntu.22.04_2026.11.sif \
  docker://boeings/r450.python310.ubuntu.22.04@sha256:224110de13b8c71294e0c37d544dd55e982d7187ce8a953ad952a9fdb59b1b2c
apptainer exec r450.python310.ubuntu.22.04_2026.11.sif R --version | head -1      # R version 4.5.0

# Docker
docker pull boeings/r450.python310.ubuntu.22.04:2026.11
docker run --rm -it -v "$PWD":/work -w /work boeings/r450.python310.ubuntu.22.04:2026.11
```

**Option B: build from the definition file.** Needs root or `--fakeroot` and network access; about 1–2 h (R is compiled from source).

```bash
apptainer build --fakeroot r450.python310.ubuntu.22.04.v3.sif env/r450.python310.ubuntu.22.04.v3.def
```

A rebuilt image will not have the same SHA-256 (package mirrors move), so use option A for exact reproduction.

Use the image wherever the job scripts expect it:

```bash
export IMG=/path/to/r450.python310.ubuntu.22.04_2026.11.sif
```

## 2. R packages (workflows A and B)

The image provides the R runtime. The analysis packages are installed into a user library that the image sees through `R_LIBS_USER`:

```bash
export R_LIBS_USER=/path/to/R/library/R-4.5        # any writable path; bind it into the container
apptainer exec --bind /path/to $IMG Rscript env/install_r_packages.R
```

`install_r_packages.R` lists the package versions used for validation (Seurat 5.5.0, DESeq2 1.48.2, ComplexHeatmap 2.24.1, ...).

## 3. Python venv (notebooks and workflow C, cESFW)

```bash
apptainer exec $IMG python3.10 -m venv --system-site-packages /path/to/venv/pfa_310
apptainer exec $IMG /path/to/venv/pfa_310/bin/pip install -r env/requirements_python.txt
export VENV=/path/to/venv/pfa_310
```

`env/requirements_python.txt` lists the python packages (including the pinned cESFW commit) used for validation.

## 4. Run

* **Interactive:** `apptainer exec --bind /path/to/data "$IMG" jupyter lab --ip=0.0.0.0 --port=8888 --no-browser`, then open `workflow_*/notebooks/*.ipynb` with the venv kernel.
* **Batch (Slurm):** set `IMG`, `VENV`, `RLIB_ROOT` (if used), `BIND_PATHS` and, if needed, `MODULE_LOAD` in the USER SETTINGS block of [`../slurm/lib/preamble.sh`](../slurm/lib/preamble.sh) or export them, then submit as described in the top-level README (add `--account` / `--partition` as your cluster requires).
* Input data locations are set in each workflow's `config.R` / `config.py` (USER SETTINGS block or environment variables).

> Note for users at the Francis Crick Institute: the validated image is also available on NEMO as `/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif` (same SHA-256 as above). This is the only site-specific path in the repository.
