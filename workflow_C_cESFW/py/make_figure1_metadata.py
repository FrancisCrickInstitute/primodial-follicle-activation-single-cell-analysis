"""make_figure1_metadata.py - recreate 'Figure1_Analysed_Metadata.csv', the cell list read by A. Radley's
cESFW feature-selection script (arthur_radley/cESFW_feature_selection_workflow.py).

The file used in the original run was not saved. Its only role in the script is its index: the IDs of the analysed
cells, written as <barcode>_<sample number> (e.g. AAACCCAAGACCATTC_1), which the script turns into the CellRanger
barcode with the sample suffix (AAACCCAAGACCATTC-1, -2, -3 for FRO575A1, A2, A3).
The same 19,717 cells are in the saved cESFW metadata of the original analysis (Gunes_Stefan_Subset_AR_Metadata.csv,
IDs written as AAACCCAAGACCATTC.1). This helper converts '.' -> '_' and keeps the column 'Timepoints'.

Usage:  python py/make_figure1_metadata.py <Gunes_Stefan_Subset_AR_Metadata.csv> [design/Figure1_Analysed_Metadata.csv]
Optional check against the CellRanger barcodes (as the script reads them):
        CELLRANGER_DIR=<dir with FRO575A{1,2,3}/outs/filtered_feature_bc_matrix> python py/make_figure1_metadata.py ...
"""
import os
import sys
import pandas as pd

src = sys.argv[1]
dst = sys.argv[2] if len(sys.argv) > 2 else "design/Figure1_Analysed_Metadata.csv"
meta = pd.read_csv(src, index_col=0, header=0)
out = pd.DataFrame({"Timepoints": meta["Timepoints"].values},
                   index=pd.Index(meta.index.str.replace(".", "_", regex=False), name=""))
assert out.index.is_unique and out.index.str.fullmatch(r"[ACGT]+_[123]").all()
out.to_csv(dst)
print(f"{dst}: {len(out)} cells;", out.index.str[-1].value_counts().sort_index().to_dict())

cr = os.environ.get("CELLRANGER_DIR", "")
if cr:
    # the script's barcode handling: sample n gets '-1' replaced by '-n'; the cell list gets '_' replaced by '-'
    bc = []
    for n, lims in [(1, "FRO575A1"), (2, "FRO575A2"), (3, "FRO575A3")]:
        b = pd.read_csv(os.path.join(cr, lims, "outs/filtered_feature_bc_matrix/barcodes.tsv.gz"), sep="\t", header=None)[0]
        bc += [x.replace("1", str(n)) for x in b] if n > 1 else list(b)
    ids = [x.replace("_", "-") for x in out.index]
    missing = sorted(set(ids) - set(bc))
    print(f"CellRanger barcodes: {len(bc)} ({len(set(bc))} unique); cell IDs found: {len(ids) - len(missing)} / {len(ids)}")
    assert not missing, missing[:5]
