# Validation: workflow_C_cESFW (Fig 1C, 1D, 1E)

Environment: apptainer `r450.python310.ubuntu.22.04.v3.sif` (python 3.10.0) with a venv built inside the image
(`workflow_C_cESFW/env_setup/setup_venv.sh`): cESFW @ `2a0efa6`, numpy 1.26.4, pandas 2.2.3, scipy 1.13.1, scikit-learn 1.5.2,
umap-learn 0.5.7, numba 0.60.0, matplotlib 3.9.4. Notebooks were executed with `slurm/run_notebooks.sh` (nbconvert, kernel
`pfa_cesfw_venv_310`, `PYTHONNOUSERSITE=1`). Run root: `<VALIDATION_DIR>/C_cESFW/`. Input paths were passed as environment variables
(`CELLRANGER_DIR`, `SAVED_CESFW_DIR`, `ORIG_H5AD`) from a site-specific submission script kept outside the repo.

## Jobs

| job | run dir | mode | result |
|---|---|---|---|
| 65985471, 65985495, 65985579, 65985655 | – | venv build | failed / cancelled: container `which`; user site-packages leaking in; the image python has no numpy/pandas; the shared preamble now needs `IMG` |
| 65985724 | – | venv build | OK |
| 65985781/82, 65985831/32 | `C_saved1/2`, `C_recompute1/2` | both | failed: `jupyter` and `jupyter-nbconvert` resolved to a user-local launcher → venv-local launchers added |
| 65985892 / 65985893 | `C_saved3` / `C_recompute3` | saved / recompute 01-06 + figs | OK (recompute 62 min); first full results |
| 65986805 | `C_saved4` | saved_intermediate | OK; added the Fig 1D k-means-label companion |
| **65987713** | **`C_saved5`** | **saved_intermediate** | **OK (2 min); validated run** |
| **65987714** | **`C_recompute4`** | **recompute 01-06 + figs** | **OK; 68 min wall time on 64 cores, max RSS 97 GB; ESS/EP step 45.3 min; validated run** |
| 65987715, 66000658 | `compare/` | validation helpers | ES ranks vs full Dataset S5; side-by-side images |
| 66000893, 66001212 | throw-away venv | final `setup_venv.sh` | first failed (quoting); the rewritten script builds a working venv (cESFW, numpy 1.26.4, umap 0.5.7, nbconvert 7.17.1, kernel `pfa_cesfw_venv_310`) |

`C_recompute3` and `C_recompute4` give identical numbers for every step (gene numbers, Procrustes values, ARIs, rankings). The recompute is deterministic with the fixed seeds.

## Per-panel verdict (saved_intermediate, job 65987713)

Side-by-side images (published | saved_intermediate | companion | recompute): `compare/compare_C_Fig1C.png`, `compare_C_Fig1D.png`, `compare_C_Fig1E.png`.

| panel | verdict | details |
|---|---|---|
| Fig 1C | **reproduced-with-differences** | Same embedding: the 8,115 saved cells, with coordinates identical to the published panel's shape. Colours are per-cell expert labels in the published palette. The published panel coloured cells by hand-assigned k-means clusters, which were not saved; the companion `Fig1C_companion_kmeans14_assigned_saved.pdf` shows a k-means (k = 14) majority-vote version. Both look like the published panel, including the Gc_3 right arm and the Gc_5 tip. |
| Fig 1D | **reproduced-with-differences** | The 40 row genes and their order are identical to the published panel: they are Dataset S5 ranks 0-9 for Gc_1-Gc_4. The block pattern matches. Cell values are mean log2(count+1) z-scored per gene (the original scale was not saved), so colours differ in detail. With expert labels, the Gc_4 × E18.5 column has 1 cell. With k-means labels (companion) it has 0 cells; the published panel shows a uniform column there. |
| Fig 1E | **reproduced** | Same embedding and the same 4 genes. log2(count+1) and the `seismic` colour map match the published scales; maxima are Nr5a2 5.88, Inha 8.54, Slc18a2 6.52 and Tnni3 6.70, against published colour bars of about 5.5-6, 8.5, 6.5 and 6.5. Expression patterns match. |

## Recompute (from CellRanger counts, job 65987714)

- **Cells:** 19,717 of 19,717 analysed cells were found in the CellRanger output. 18,201 genes are detected in more than 30 cells.
  - The Fig 1C set has 8,115 cells: 8,087 Ep_1/Gc_1-5 plus Ot_1 17, Im_1 8, Mc_4 2 and Mc_5 1.
  - The expert Ep_1 + Gc_1-5 set has 8,858 cells; 771 of them are not in Fig 1C.
  - The Fig 1C cells were selected by A. Radley's Louvain clusters 3, 5, 7, 8, 10, 11, 13, 14, 16, 18, 22 and 23 of the cESFW embedding.
- **cESFW features:** 17,328 `Used_Features`. This equals the 17,328 genes ranked in Dataset S5 and shows that cESFW ran on all 19,717 cells; a run on the 8,115 Fig 1C cells gives 15,044 (sandbox diagnostic, not a validated run). ESS/EP matrices are 17,328 × 17,328.
- **Gene set:** the edge filter leaves 14,190 genes, from which the top 6,000 are taken. The gene-UMAP cut x < 8 keeps **4,532** genes (original run: 4,376).
  Since this validation, steps 02-03 run A. Radley's script itself; it gives the same 4,532 genes (section below).
  The cut falls in a wide gap between the two gene groups in the new layout (`step03_gene_UMAP_top6000.pdf`), so the as-run rule transfers. *Overlap with the published gene list cannot be assessed*: the 4,376-gene list was not saved.
- **Embedding** (UMAP on all 19,717 cells, 4,532 genes; the settings were not recorded, so four candidates were tested):

| variant | settings | Procrustes disparity, all 19,717 cells | Procrustes disparity, Fig 1C cells | shared 15-NN, Fig 1C cells | runtime (min) |
|---|---|---:|---:|---:|---:|
| **corr_scaled** (default) | cESFW-scaled matrix, correlation, n_neighbors 50, min_dist 0.1 | 0.340 | **0.074** | 0.061 | 3.8 |
| corr_log2 | log2(count+1), same UMAP | 0.468 | 0.189 | 0.084 | 2.9 |
| corr_counts | raw counts, same UMAP | 0.508 | 0.340 | 0.029 | 2.9 |
| seurat_like | CP10k log, scaled, PCA 30, cosine, 30 / 0.3 | 0.620 | 0.096 | 0.070 | 0.5 |

  `corr_scaled` gives the published topology: the Ep_1 bar at the top, Gc_1 and Gc_2 at top right, the right arm ending in Gc_5, and the left branch Gc_2 → Gc_3 → Gc_4 (`step04_embedding_overlay.pdf`).
  The main difference is that the left Gc_2 strand no longer joins the top bar. Local neighbourhoods differ strongly (6 % shared 15-NN), as expected for a new UMAP run.
- **k-means (k = 14, 2-D embedding, seed 0) on the 8,115 cells:**
  - ARI between k-means on the recomputed and on the saved embedding: 0.541.
  - ARI k-means vs saved Louvain clusters: 0.628 (saved embedding) and 0.536 (recomputed).
  - Majority labels agree with the expert labels for 75.5 % (saved) and 75.7 % (recomputed) of cells.
  - On the recomputed embedding no cluster gets a Gc_5 majority (the 208 Gc_5 cells fall into a Gc_3-majority cluster), so Gc_5 is empty in that labelling.
- **ES ranking vs Dataset S5** (`compare/es_vs_DatasetS5_C_recompute4.tsv`). Top-N = overlap with the S5 top N; ρ = Spearman over about 17,280 genes against the full S5 ranks (17,314 of 17,328 parsed from the PDF):

| labelling | Ep_1 top10 / ρ | Gc_1 top10 / ρ | Gc_2 top10 / ρ | Gc_3 top10 / ρ | Gc_4 top10 / ρ | Gc_5 top10 / ρ |
|---|---|---|---|---|---|---|
| k-means, recomputed embedding (used by recompute Fig 1D) | 10 / 0.994 | 7 / 0.976 | 3 / 0.921 | 7 / 0.975 | 5 / 0.982 | 0 / 0.013 (no Gc_5 cells) |
| k-means, saved embedding | 9 / 0.994 | 8 / 0.993 | 0 / 0.747 | 6 / 0.953 | 5 / 0.988 | 5 / 0.823 |
| expert per-cell labels | 9 / 0.998 | 8 / 0.988 | 3 / 0.908 | 5 / 0.979 | 6 / 0.996 | 7 / 0.881 |
| saved Louvain clusters → majority label | 10 / 0.997 | 9 / 0.976 | 0 / 0.742 | 6 / 0.950 | 6 / 0.994 | 4 / 0.750 |

  The ESS calculation reproduces: full-rank correlations are 0.92-0.998 for Ep_1 and Gc_1-Gc_4, and the S5 top gene is at rank 0-1 for Ep_1, Gc_1, Gc_3 (Slc18a2) and Gc_4 in the k-means labelling of the recomputed embedding.
  The exact top 10 depends on which cells carry each label. The published hand assignment of the 14 k-means clusters was not saved, so it cannot be reproduced exactly; Gc_2 is the most sensitive label.
  In the recompute, Gc_3 keeps Slc18a2 (rank 0), Nr5a2, Zg16, Inha, Kazald1, Tnni3 and Fam13a in its top 10. Amh, Hsd17b1 and Hsd3b1 enter; S5 has them at ranks 10-15.
- **Figures** (`C_recompute4/.../figures`): Fig 1C and 1E on the recomputed embedding (similarity-aligned to the saved one for orientation; zoomed to the central 99 % of cells). Fig 1D uses the recomputed top 10, with columns from the recomputed k-means labels.

## A. Radley's cESFW feature-selection script (steps 02-03)

Steps 02-03 now run the script written by Arthur Radley (`workflow_C_cESFW/arthur_radley/`; from aradley/Taylor_Pregranulosa_Cells,
commit `7bcb81a`, included from the author's public repository). `arthur_radley/original/` holds byte-identical copies (git blob hashes checked
against the commit tree); the runnable copy differs by 19 changed and 2 added lines (input/output folders and cores from environment
variables, `.gz` CellRanger files, `np.save` lines uncommented, `plt.savefig` instead of `plt.show()`; `arthur_radley/CHANGES.diff`).
The cell list `design/Figure1_Analysed_Metadata.csv` was recreated with `py/make_figure1_metadata.py`; all 19,717 IDs match a CellRanger
barcode after the script's suffix handling.

### Jobs

| job | what | result |
|---|---|---|
| 66319141 (array 0-8), 66322637, 66324867 | venvs for the version grid (image python 3.10) | OK; the umap 0.5.4 sets were rebuilt with pynndescent 0.5.11 (0.5.10 fails in `rptree_leaf_array_parallel` with numba 0.57.1 and 0.58.1) |
| 66320653 | end-to-end run of the script | failed: `/usr/bin/time` is not in the image (job script only) |
| **66322635** | **end-to-end run of the script** (venv = `env/requirements_python.txt`, 64 cores) | **OK; 54.3 min, max RSS 114 GB** |
| 66322636 | comparison with the earlier re-implementation (`C_recompute4`) | OK |
| 66320655/56, 66320924-31, 66322638-66322731, 66324868-77, 66326118-27, 66326138-57 | post-ESS version grid (110 runs) | OK except the pynndescent 0.5.10 runs (rebuilt, see above) |
| 66325060 | workflow venv from `env_setup/setup_venv.sh` (now with plotly) | OK |
| 66328240 | workflow recompute 01-06 + fig_1C/1D/1E with the new steps 02-03 | 01-05, fig_1C, fig_1E OK (step 02 30.0 min on 64 cores); 06 failed at container start (Singularity "failed to mount squashfs filesystem: file exists"), so fig_1D failed |
| 66333973 | 06 + fig_1D re-executed in the same run folder | OK |

### Results

| quantity | A. Radley's script (66322635) | earlier re-implementation |
|---|---:|---:|
| cells | 19,717 | 19,717 |
| genes in > 30 cells | 18,201 | 18,201 |
| `Used_Features` | 17,328 | 17,328 |
| after the edge filter | 14,190 | 14,190 |
| top genes | 6,000 | 6,000 |
| gene-UMAP x < 8 | **4,532** | 4,532 |

- `ESSs.npy` and `EPs.npy`: bit-identical (max |difference| 0). `Used_Features` (same order), the other cESFW objects, the edge-filtered genes,
  the feature weights and the top-6,000 order are identical. The 4,532 genes are the same set (Jaccard 1.0); the gene-UMAP coordinates differ
  (different number of numba threads) but the x < 8 cut keeps the same genes.
- Workflow recompute (66328240 + 66333973): same numbers; `03_cesfw_genes.tsv`, all `04_umap_*.tsv`, `05_labels.tsv`, the step 06 tables and the
  Fig 1D values are byte-identical to `C_recompute4` (normalised feature weights within 4 × 10⁻²¹). Procrustes disparity (corr_scaled) 0.340 on all cells
  and **0.074** on the Fig 1C cells; top-10 overlap with Dataset S5 (k-means, recomputed embedding) Ep_1 10, Gc_1 7, Gc_2 3, Gc_3 7, Gc_4 5.
  Panel verdicts are unchanged.

### Gene-UMAP cut: version grid

The original run kept 4,376 genes; that list was not saved. The post-ESS part of the script (verbatim lines, from "Load the feature IDs" to the end)
was run on the saved ESS/EP matrices in separate venvs: (i) cESFW's pins numpy 1.23.5 / pandas 1.5.3 / scipy 1.10.1 and (ii) numpy 1.26.4 with the same
pandas/scipy, each with umap-learn 0.5.3-0.5.6 and numba / pynndescent / scikit-learn of the same period (matplotlib 3.7.3, plotly 5.18.0), and the
workflow stack (ref). Threads: `NUMBA_NUM_THREADS` = `OMP_NUM_THREADS` = `OPENBLAS_NUM_THREADS` = n, with n cores allocated.
Values: genes with gene-UMAP x < 8; * = the cut does not fall in the largest x-gap of the layout (it cuts through a group of genes).

| set | numpy | umap-learn | numba | pynndescent | scikit-learn | 1 thr | 2 thr | 4 thr | 6 thr | 8 thr | 10 thr | 12 thr | 16 thr | 24 thr | 32 thr |
|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| i | 1.23.5 | 0.5.3 | 0.56.4 | 0.5.8 | 1.1.3 | 4,524* | 4,534 | 4,532 | 4,532 | 4,532 | 4,533 | 4,483* | 4,533 | 2,991* | 1,941* |
| i | 1.23.5 | 0.5.4 | 0.57.1 | 0.5.11 | 1.3.0 | 4,400* | 4,533 | 2,230* | 4,532 | 4,509* | 2,390* | 4,532 | 4,532 | 4,532 | 4,533 |
| i | 1.23.5 | 0.5.5 | 0.58.1 | 0.5.11 | 1.3.2 | 4,400* | 4,533 | 2,230* | 4,532 | 4,509* | 2,390* | 4,532 | 4,532 | 4,532 | 4,533 |
| i | 1.23.5 | 0.5.6 | 0.59.1 | 0.5.12 | 1.4.2 | 4,400* | 4,532 | 4,532 | 4,533 | 4,532 | 4,533 | 4,532 | 4,443* | 4,454* | 4,532 |
| ii | 1.26.4 | 0.5.3 | 0.58.1 | 0.5.8 | 1.1.3 | 4,533 | 4,532 | 4,532 | 4,532 | 4,532 | 4,521* | 4,532 | 4,533 | 4,533 | 1,896* |
| ii | 1.26.4 | 0.5.4 | 0.58.1 | 0.5.11 | 1.3.0 | 4,400* | 4,533 | 2,230* | 4,532 | 4,509* | 2,390* | 4,532 | 4,532 | 4,532 | 4,533 |
| ii | 1.26.4 | 0.5.5 | 0.58.1 | 0.5.11 | 1.3.2 | 4,400* | 4,533 | 2,230* | 4,532 | 4,509* | 2,390* | 4,532 | 4,532 | 4,532 | 4,533 |
| ii | 1.26.4 | 0.5.6 | 0.59.1 | 0.5.12 | 1.4.2 | 4,400* | 4,532 | 4,532 | 4,533 | 4,532 | 4,533 | 4,532 | 4,443* | 4,454* | 4,532 |
| ref | 1.26.4 | 0.5.7 | 0.60.0 | 0.5.13 | 1.5.2 | 4,532 | 4,532 | 4,532 | 4,532 | 4,532 | 4,532 | 4,532 | 4,532 | 4,532 | 4,532 |

- Edge-filtered genes (14,190) and the top-6,000 list are identical in all 110 runs. Each layout is deterministic for a given package set and thread
  count (20 replicate runs identical).
- No combination gives 4,376; the closest is 4,400 (umap-learn 0.5.4-0.5.6, 1 thread), a layout in which x = 8 cuts through a group (179 genes with
  7 < x < 9; gap at the cut 0.09). In 62 of 90 runs the cut falls in the largest gap, between 4,532-4,534 genes and the rest.
- For umap-learn 0.5.4-0.5.6 numpy 1.23.5 and 1.26.4 give identical results; for 0.5.3 the numpy 1.26.4 set needs numba 0.58.1 instead of 0.56.4
  and differs at 6 of 10 thread counts. pynndescent 0.5.10 (period-matched for umap-learn 0.5.4) fails with numba 0.57.1/0.58.1; 0.5.11 was used.
- Result: the script keeps the workflow stack (`env/requirements_python.txt`, umap-learn 0.5.7 / numba 0.60.0), which gives 4,532 at every thread count
  tested. The cut and all other parameters are used as written. No separate pinned environment was added, because no tested package set gives 4,376.

## Changes made in this validation loop

1. Built the venv inside the image: `env_setup/setup_venv.sh` and `env/requirements_python.txt`, with cESFW at a pinned commit installed with `--no-deps`. Added venv-local `jupyter` and `jupyter-nbconvert` launchers and `PYTHONNOUSERSITE=1` so a user site cannot leak in.
2. `slurm/run_notebooks.sh` (shared): the nbconvert cell timeout is now `${NB_TIMEOUT:-3000}` (minimal fix: the ESS cell runs about 45 min). The default is unchanged.
3. `config.py` uses generic placeholder paths (`DATA_ROOT=/path/to/data`, `CELLRANGER_DIR`, `SAVED_CESFW_DIR`, `ORIG_H5AD`) and has a safety check against writing into the input folders.
4. Added `py/extract_dataset_s5.py` and `reference_values/` (Dataset S5 top 100 and the Fig 1D rows as printed).
5. Step 06 has four labellings (adds saved Louvain → majority). Fig 1D has a k-means-label companion, and the recompute UMAP panels are zoomed to the central 99 % of cells.
6. Steps 02-03 run A. Radley's script (`arthur_radley/`, unchanged apart from the listed minimal changes) instead of the re-implementation;
   `py/functions.py::feature_weights` (the re-implemented feature weighting) was removed, `cesfw_scale` is kept for step 04. Added
   `design/Figure1_Analysed_Metadata.csv`, `py/make_figure1_metadata.py`, `py/arthur_runner.py`, `config.py` entries `FIG1_METADATA`, `ARTHUR_SCRIPT`,
   `CESFW_PYTHON`, and plotly to `env/requirements_python.txt`.
