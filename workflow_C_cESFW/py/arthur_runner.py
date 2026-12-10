"""arthur_runner.py - run A. Radley's cESFW feature-selection script (arthur_radley/cESFW_feature_selection_workflow.py)
unchanged and record the values it keeps in memory only (cell and gene numbers, edge-filtered genes, feature weights,
gene UMAP), so that the later steps of workflow_C_cESFW can use them.

The script is executed with runpy.run_path (same as 'python cESFW_feature_selection_workflow.py'); its global variables
are returned. Its own outputs (cESFW objects, ESSs.npy, EPs.npy, Gene_Cluster.png, Saved_cESFW_Genes.npy) are
written by the script to CESFW_OUTPUT_DIR.

Command line (standalone run):
  python py/arthur_runner.py --cellranger-dir <dir> --metadata design/Figure1_Analysed_Metadata.csv \
      --input-dir <new folder> --output-dir <new folder> --record-dir <folder> --cores 64
"""
import argparse
import json
import os
import runpy
import time

import numpy as np
import pandas as pd

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "arthur_radley", "cESFW_feature_selection_workflow.py")
LIMS_IDS = ["FRO575A1", "FRO575A2", "FRO575A3"]


def stage_input_dir(input_dir, cellranger_dir, metadata_csv):
    """Create the input folder layout the script expects (as in the original 'Gunes_path' folder) with symbolic links:
    <input_dir>/FRO575A{1,2,3} -> <cellranger_dir>/FRO575A{1,2,3}, <input_dir>/Figure1_Analysed_Metadata.csv -> metadata_csv.
    Nothing is copied or written into the CellRanger folders."""
    os.makedirs(input_dir, exist_ok=True)
    links = {l: os.path.join(os.path.abspath(cellranger_dir), l) for l in LIMS_IDS}
    links["Figure1_Analysed_Metadata.csv"] = os.path.abspath(metadata_csv)
    for name, target in links.items():
        assert os.path.exists(target), target
        p = os.path.join(input_dir, name)
        if os.path.islink(p):
            os.remove(p)
        os.symlink(target, p)
    return input_dir


def run_script(input_dir, output_dir, cores, script=SCRIPT):
    """Execute the script; returns (globals dict, runtime in minutes)."""
    os.makedirs(output_dir, exist_ok=True)
    os.environ["CESFW_INPUT_DIR"] = input_dir
    os.environ["CESFW_OUTPUT_DIR"] = output_dir
    os.environ["CESFW_CORES"] = str(cores)
    os.environ.setdefault("MPLBACKEND", "Agg")
    t0 = time.time()
    g = runpy.run_path(script, run_name="__main__")
    return g, (time.time() - t0) / 60


def record(g, record_dir, runtime_min=None, prefix="02_arthur_"):
    """Write the in-memory results of the script as tables (no recomputation)."""
    os.makedirs(record_dir, exist_ok=True)
    feats = np.asarray(g["Subset_Used_Features"])
    pd.DataFrame({"gene": feats, "feature_weight": g["Feature_Weights"],
                  "nn_feature_weight": g["Normalised_Network_Feature_Weights"],
                  "n_edges": np.asarray(g["Significant_Genes_Per_Gene"]).ravel()}).sort_values(
        "nn_feature_weight", ascending=False).to_csv(os.path.join(record_dir, prefix + "feature_weights.tsv"), sep="\t", index=False)
    emb = g["Gene_Embedding"]
    keep = np.zeros(len(g["Selected_Genes"]), bool); keep[g["Keep_Genes"]] = True
    pd.DataFrame({"gene": g["Selected_Genes"], "gene_umap_1": emb[:, 0], "gene_umap_2": emb[:, 1], "kept": keep}).to_csv(
        os.path.join(record_dir, prefix + "top6000_gene_umap.tsv"), sep="\t", index=False)
    pd.Series(g["Gunes_Data"].index, name="cell").to_csv(os.path.join(record_dir, prefix + "cells.tsv"), sep="\t", index=False)
    summ = {"n_cells": int(g["Gunes_Data"].shape[0]), "n_genes_gt30cells": int(g["Gunes_Data"].shape[1]),
            "n_used_features": int(len(g["Used_Features"])), "n_after_edge_filter": int(len(feats)),
            "n_top": int(len(g["Selected_Genes"])), "n_cesfw_genes": int(len(g["Cluster_Use_Gene_IDs"])),
            "runtime_min": None if runtime_min is None else round(runtime_min, 2)}
    json.dump(summ, open(os.path.join(record_dir, prefix + "summary.json"), "w"), indent=1)
    return summ


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cellranger-dir", required=True)
    ap.add_argument("--metadata", default=os.path.join(os.path.dirname(SCRIPT), "..", "design", "Figure1_Analysed_Metadata.csv"))
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--record-dir", required=True)
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "3")))
    a = ap.parse_args()
    stage_input_dir(a.input_dir, a.cellranger_dir, a.metadata)
    g, rt = run_script(a.input_dir, a.output_dir, a.cores)
    print(json.dumps(record(g, a.record_dir, rt), indent=1))
