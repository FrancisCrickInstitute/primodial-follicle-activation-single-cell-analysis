"""Helper functions for workflow_C_cESFW (cESFW feature selection, embedding, ES ranking, Fig 1C-1E).

The cESFW steps follow aradley/Taylor_Pregranulosa_Cells ('cESFW feature selection workflow', 2024-08-13)
and the conventions of aradley/cESFW_Embryo_Topology_Paper (cluster ESS ranking = Ranked_Genes table).
"""
import os, time
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

LABELS = ["Ep_1", "Gc_1", "Gc_2", "Gc_3", "Gc_4", "Gc_5"]
TIMEPOINTS = ["E185", "PD4", "PD7"]
TIMEPOINT_TITLES = {"E185": "E18.5", "PD4": "PND4", "PD7": "PND7"}


# ---------------------------------------------------------------- inputs
def ar_to_barcode(cell_ids):
    """AR metadata IDs 'AAAC...GAG.1' -> CellRanger-style 'AAAC...GAG-1' (suffix = library, see design/samples.tsv)."""
    return pd.Index(cell_ids).str.replace(".", "-", regex=False)


def ar_to_seurat(cell_ids):
    """AR metadata IDs 'AAAC...GAG.1' -> Seurat / h5ad cellID 'AAAC...GAG_1'."""
    return pd.Index(cell_ids).str.replace(".", "_", regex=False)


def read_cellranger(cellranger_dir, samples):
    """Read the filtered CellRanger matrices of all libraries (cells x genes, sparse CSR).
    Barcode suffix '-1' is replaced by the library suffix of design/samples.tsv, as in the published script."""
    mats, barcodes, genes = [], [], None
    for _, s in samples.iterrows():
        d = os.path.join(cellranger_dir, s["lims_id"], "outs", "filtered_feature_bc_matrix")
        m = scipy.io.mmread(os.path.join(d, "matrix.mtx.gz")).tocsr().T.tocsr()
        bc = pd.read_csv(os.path.join(d, "barcodes.tsv.gz"), header=None)[0]
        bc = bc.str.replace(r"-1$", "-" + str(s["barcode_suffix"]), regex=True)
        f = pd.read_csv(os.path.join(d, "features.tsv.gz"), sep="\t", header=None)
        if genes is None:
            genes = f[1].values
        assert (f[1].values == genes).all(), "feature order differs between libraries"
        mats.append(m); barcodes += list(bc)
    X = sp.vstack(mats).tocsr()
    # as run: Gunes_Data.loc[:, ~Gunes_Data.columns.duplicated()] keeps the first of duplicated gene symbols
    keep = ~pd.Index(genes).duplicated()
    return X[:, keep], pd.Index(barcodes), pd.Index(genes[keep])


def read_h5ad_obs(path, columns):
    """Read selected obs columns from an .h5ad file with h5py only (no anndata needed)."""
    import h5py
    out = {}
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        for k in columns:
            g = obs[k]
            if isinstance(g, h5py.Group):              # anndata >= 0.8 categorical
                cats = g["categories"][:].astype(str); out[k] = cats[g["codes"][:]]
            else:
                v = g[:]
                if "categories" in g.attrs:            # anndata < 0.8 categorical
                    cats = obs[g.attrs["categories"]][:].astype(str); v = cats[v]
                out[k] = v.astype(str) if v.dtype.kind in "OS" else v
    return pd.DataFrame(out)


def read_cell_metadata(cfg):
    """One row per cell of the full analysed dataset (19,717 cells): AR embedding/clusters, timepoint,
    AR-subset flag and the expert (conventional workflow) label imported via the original cell IDs."""
    full = pd.read_csv(cfg.AR_FULL_META, index_col=0)
    sub = pd.read_csv(cfg.AR_SUBSET_META, index_col=0)
    obs = read_h5ad_obs(cfg.ORIG_H5AD, ["cellID", "clusterName"]).set_index("cellID")
    meta = pd.DataFrame({
        "ar_id": full.index,
        "barcode": ar_to_barcode(full.index),
        "cellID": ar_to_seurat(full.index),
        "timepoint": full["Timepoints"].values,
        "ar_cluster": full["seurat_clusters"].values,
        "UMAP_1": full["UMAP_1"].values, "UMAP_2": full["UMAP_2"].values,
        "in_ar_subset": full.index.isin(sub.index),
    })
    meta["expert_label"] = obs.reindex(meta["cellID"])["clusterName"].values
    assert meta["expert_label"].notna().all(), "cells without expert label"
    return meta.set_index("barcode", drop=False)


def select_cells(meta, cell_set):
    """'ar_subset' (as run; 8,115 cells of Fig 1C) or 'expert_EpGc' (Ep_1 + Gc_1-5 expert labels; 8,858 cells)."""
    if cell_set == "ar_subset":
        return meta.index[meta["in_ar_subset"]]
    if cell_set == "expert_EpGc":
        return meta.index[meta["expert_label"].isin(LABELS)]
    raise ValueError(cell_set)


# ---------------------------------------------------------------- cESFW scaling (as published)
def cesfw_scale(counts_dense):
    """log2(x+1); clip each gene at its 97.5th percentile (or max if that is 0); divide by gene max."""
    S = np.log2(counts_dense + 1.0)
    upper = np.percentile(S, 97.5, axis=0)
    mx = S.max(axis=0)
    upper[upper == 0] = mx[upper == 0]
    S = np.minimum(S, upper)
    S = S / S.max(axis=0)
    return S


# ---------------------------------------------------------------- embedding comparison
def procrustes_align(X, Y):
    """Similarity (rotation/reflection + uniform scale + shift) of X onto reference Y.
    Returns aligned X and the disparity (scipy definition, both standardised; 0 = identical)."""
    from scipy.spatial import procrustes
    Yc = Y - Y.mean(0); Xc = X - X.mean(0)
    U, s, Vt = np.linalg.svd(Xc.T @ Yc)
    R = U @ Vt
    scale = s.sum() / (Xc ** 2).sum()
    Xa = scale * Xc @ R + Y.mean(0)
    _, _, disparity = procrustes(Y, X)
    return Xa, disparity


def knn_overlap(X, Y, k=15):
    """Mean fraction of shared k nearest neighbours between two embeddings of the same cells."""
    from sklearn.neighbors import NearestNeighbors
    a = NearestNeighbors(n_neighbors=k + 1).fit(X).kneighbors(X, return_distance=False)[:, 1:]
    b = NearestNeighbors(n_neighbors=k + 1).fit(Y).kneighbors(Y, return_distance=False)[:, 1:]
    return float(np.mean([len(set(a[i]) & set(b[i])) / k for i in range(len(a))]))


# ---------------------------------------------------------------- k-means + label assignment
def kmeans_majority_labels(coords, expert_labels, k=14, seed=0):
    """k-means on the embedding; each cluster gets the expert label held by most of its cells.
    As run: the published assignment was manual; the majority vote is our reproducible stand-in."""
    from sklearn.cluster import KMeans
    km = KMeans(n_clusters=k, random_state=seed, n_init=10).fit(coords)
    tab = pd.crosstab(km.labels_, np.asarray(expert_labels))
    mapping = tab.idxmax(axis=1).to_dict()
    assigned = np.array([mapping[c] for c in km.labels_])
    return km.labels_, assigned, tab


# ---------------------------------------------------------------- ES ranking per label
def es_ranked_genes(label_vector_by_name, cesfw_dir):
    """cESFW.Calculate_Individual_ESS_EPs for each label (1 = cell in label, over all cells of the cESFW run).
    Returns (ESS table genes x labels, ranked-gene table: rank x labels) as in Dataset S5."""
    import cESFW
    used = np.load(os.path.join(cesfw_dir, "Used_Features.npy"), allow_pickle=True)
    ess = {}
    for name, v in label_vector_by_name.items():
        v = np.asarray(v, dtype=float)
        if v.sum() > len(v) / 2:   # as in the embryo workflow: flip if the label covers > half the cells
            v = 1 - v
        e, _ = cESFW.Calculate_Individual_ESS_EPs(v, cesfw_dir.rstrip("/") + "/")
        ess[name] = e
    ess = pd.DataFrame(ess, index=used)
    ranked = pd.DataFrame({c: ess.index[np.argsort(-ess[c].values)] for c in ess.columns})
    ranked.index.name = "ES_rank"
    return ess, ranked


def topn_overlap(ranked, reference, n=10):
    rows = []
    for c in reference.columns:
        if c not in ranked.columns:
            continue
        a, b = list(ranked[c][:n]), list(reference[c][:n])
        rows.append(dict(label=c, n=n, overlap=len(set(a) & set(b)), same_order=a == b,
                         missing=[g for g in b if g not in a], extra=[g for g in a if g not in b]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- figures
def log2_expression(counts_csr, genes, gene_list):
    idx = [genes.get_loc(g) for g in gene_list]
    return pd.DataFrame(np.log2(counts_csr[:, idx].toarray() + 1.0), columns=gene_list)


def heatmap_matrix(expr, labels, timepoints, label_order, tp_order=TIMEPOINTS, clip=2.0):
    """Mean log2(count+1) per label x timepoint, z-scored per gene across the columns."""
    cols, mat = [], []
    for l in label_order:
        for t in tp_order:
            m = (np.asarray(labels) == l) & (np.asarray(timepoints) == t)
            cols.append((l, t))
            mat.append(expr[m].mean(axis=0).values if m.sum() else np.full(expr.shape[1], np.nan))
    M = pd.DataFrame(np.array(mat).T, index=expr.columns, columns=pd.MultiIndex.from_tuples(cols))
    Z = M.sub(M.mean(axis=1), axis=0).div(M.std(axis=1, ddof=1), axis=0)
    return M, Z.clip(-clip, clip)


def save_fig(fig, path_pdf):
    fig.savefig(path_pdf, bbox_inches="tight")
    fig.savefig(path_pdf.replace(".pdf", ".png"), dpi=200, bbox_inches="tight")
    print("written:", path_pdf)


def plot_umap_labels(coords, labels, palette, title, ax, order=LABELS, s=2):
    labels = np.asarray(labels)
    rng = np.random.default_rng(1)
    idx = rng.permutation(len(labels))         # random draw order, so no label hides another
    ax.scatter(coords[idx, 0], coords[idx, 1], s=s, c=[palette[l] for l in labels[idx]], linewidths=0)
    for l in order:
        ax.scatter([], [], s=20, c=palette[l], label=l)
    ax.legend(loc="lower right", ncol=2, fontsize=7, frameon=True, markerscale=1.2)
    ax.set_title(title, fontsize=10, fontweight="bold"); ax.set_xticks([]); ax.set_yticks([])


def plot_umap_expression(coords, values, gene, ax, cmap="seismic", s=2):
    import matplotlib.pyplot as plt
    o = np.argsort(values)                        # highest expression drawn last
    sc = ax.scatter(coords[o, 0], coords[o, 1], c=np.asarray(values)[o], s=s, cmap=cmap, linewidths=0)
    cb = plt.colorbar(sc, ax=ax, fraction=0.04, pad=0.01); cb.set_label(r"$log_2$(Expression)", fontsize=7)
    ax.set_title(gene, fontsize=10, fontstyle="italic"); ax.set_xticks([]); ax.set_yticks([])
    return float(np.max(values))


def plot_es_heatmap(Z, genes_by_label, palette, title, path_pdf):
    import matplotlib.pyplot as plt
    labs = list(genes_by_label.keys())
    rows = [g for l in labs for g in genes_by_label[l]]
    Zp = Z.loc[rows, [c for c in Z.columns if c[0] in labs]]
    fig, ax = plt.subplots(figsize=(4.2, 0.16 * len(rows) + 1.2))
    im = ax.imshow(Zp.values, aspect="auto", cmap="RdYlBu_r", vmin=-2, vmax=2, interpolation="nearest")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows, fontsize=6, fontstyle="italic")
    ax.yaxis.tick_right()
    ax.set_xticks(range(Zp.shape[1])); ax.set_xticklabels([TIMEPOINT_TITLES[c[1]] for c in Zp.columns], fontsize=5)
    ax.xaxis.tick_top()
    for i, l in enumerate(labs):
        ax.text(3 * i + 1, 1.0 + 0.3 / fig.get_figheight(), l, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8, color=palette[l], fontweight="bold")
    for x in np.arange(3, Zp.shape[1], 3) - 0.5:
        ax.axvline(x, color="black", lw=0.8)
    for y in np.cumsum([len(genes_by_label[l]) for l in labs])[:-1] - 0.5:
        ax.axhline(y, color="black", lw=0.8)
    ax.set_xticks(np.arange(-0.5, Zp.shape[1]), minor=True); ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color="white", lw=0.5); ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.25, shrink=0.3); cb.set_label("Z-score", fontsize=7)
    ax.set_title(title, fontsize=9, fontweight="bold", pad=50)
    save_fig(fig, path_pdf)
    return fig


# ---------------------------------------------------------------- figure inputs for both paths
def figure_data(cfg):
    """Cells of Fig 1C with coordinates, labels, timepoints and raw counts.
    saved_intermediate: saved AR embedding (8,115 cells), expert labels, counts from CellRanger;
                        'label' = expert label; 'label_kmeans' = k-means (k=14) majority label on the saved embedding.
    recompute:          WORK_DIR outputs (steps 01, 04, 05); coordinates similarity-aligned to the saved embedding
                        (orientation only); 'label' = k-means majority label on the recomputed embedding."""
    if cfg.REPRODUCE_PATH == "recompute":
        cells = pd.read_csv(os.path.join(cfg.WORK_DIR, "01_cells.tsv"), sep="\t").set_index("barcode", drop=False)
        labs = pd.read_csv(os.path.join(cfg.WORK_DIR, "05_labels.tsv"), sep="\t").set_index("barcode")
        E = pd.read_csv(os.path.join(cfg.WORK_DIR, f"04_umap_{cfg.UMAP_DEFAULT}.tsv"), sep="\t", index_col=0)
        keep = labs.index
        coords, _ = procrustes_align(E.loc[keep].values, cells.loc[keep, ["UMAP_1", "UMAP_2"]].values)
        X = sp.load_npz(os.path.join(cfg.WORK_DIR, "01_counts.npz"))
        genes = pd.Index(pd.read_csv(os.path.join(cfg.WORK_DIR, "01_genes.tsv"), sep="\t")["gene"])
        X = X[cells.index.get_indexer(keep)]
        return dict(coords=coords, label=labs["assigned_recompute"].values, label_kmeans=labs["assigned_recompute"].values,
                    kmeans=labs["kmeans_recompute"].values, expert=labs["expert_label"].values,
                    timepoint=labs["timepoint"].values, X=X, genes=genes, barcodes=keep)
    meta = read_cell_metadata(cfg)
    meta = meta[meta["in_ar_subset"]]
    samples = pd.read_csv(cfg.SAMPLES_TSV, sep="\t")
    X, barcodes, genes = read_cellranger(cfg.CELLRANGER_DIR, samples)
    idx = barcodes.get_indexer(meta.index); assert (idx >= 0).all()
    coords = meta[["UMAP_1", "UMAP_2"]].values
    km, assigned, _ = kmeans_majority_labels(coords, meta["expert_label"], cfg.KMEANS_K, cfg.KMEANS_SEED)
    return dict(coords=coords, label=meta["expert_label"].values, label_kmeans=assigned, kmeans=km,
                expert=meta["expert_label"].values, timepoint=meta["timepoint"].values, X=X[idx], genes=genes,
                barcodes=meta.index)


def robust_limits(ax, coords, q=0.5, margin=0.05):
    """Zoom to the central (q .. 100-q percentile) range: a few far-away cells of a new UMAP otherwise shrink the plot."""
    lo, hi = np.percentile(coords, [q, 100 - q], axis=0); pad = (hi - lo) * margin
    ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0]); ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
