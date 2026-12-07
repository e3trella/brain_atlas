# Is a sample's gene mask = genes with any count in any cell of that sample (all cell types)? (printed only)
import h5py
import numpy as np
import pandas as pd

f = h5py.File("data/processed/Atlas_20260721/merged_rna.h5ad", "r")
c = f["obs/batch"]
cats = c["categories"][:].astype(str)
codes = c["codes"][:]
indptr = f["X/indptr"][:]
for b in ["MDD_F1", "NIH01", "AD_3329", "GSM7698206_M1_Opioid", "IGF113057_AD_SSC"]:
    rows = np.where(codes == np.where(cats == b)[0][0])[0]
    assert np.all(np.diff(rows) == 1), "rows of a sample are not contiguous"
    lo, hi = indptr[rows[0]], indptr[rows[-1] + 1]
    det = np.zeros(f["var/_index"].shape[0], bool)
    det[np.unique(f["X/indices"][lo:hi])] = True
    m = f[f"uns/mask_{b}"][:] > 0
    print(f"{b}: all cells {len(rows)}, detected genes {det.sum()}, mask {m.sum()}, "
          f"detected & masked-out {(det & ~m).sum()}, in mask & never detected {(m & ~det).sum()}")
