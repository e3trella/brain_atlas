# 06_check_masks.py: inspection only. For a few batches, compares the gene mask in uns (mask_<batch>) with the counts
# of all cells of the batch in the measured snRNA h5ad: do mask-0 genes have any counts, and are mask-1 genes all zero?
import h5py
import numpy as np
import pandas as pd

H5 = "data/processed/Atlas_20260721/merged_rna.h5ad"
TD = "tasks/20261113_micro_eda/20261209_c3_disease_de"

f = h5py.File(H5, "r")
X = f["X"]
ng = X.attrs["shape"][1]
b = f["obs"]["batch"]
cats = np.array([x.decode() if isinstance(x, bytes) else x for x in b["categories"][:]])
codes = b["codes"][:]

c3 = pd.read_csv(f"{TD}/results/c3_cells.csv")
c3 = c3[c3.DATA_MODALITY != "snATAC"]
# per dataset of the 8 comparisons, the C3 batch with the fewest measured genes, plus AD_RNA_NC_1
ds = ["AD_Multi_SA", "ALSFTLD_RNA_CNS", "Drug_RNA_NC_1", "PD_Multi_NA_1", "PD_RNA_Brain", "PD_RNA_MN", "PD_RNA_STM",
      "AD_RNA_NC_1"]
rows = []
for d in ds:
    bs = c3.loc[c3.DATASET == d, "batch"].unique()
    nm = {x: int(f["uns"][f"mask_{x}"][()].sum()) for x in bs}
    bt = min(nm, key=nm.get)
    mask = f["uns"][f"mask_{bt}"][()].ravel() > 0
    r = np.flatnonzero(codes == np.flatnonzero(cats == bt)[0])
    contiguous = r[-1] - r[0] + 1 == len(r)
    ip = X["indptr"]
    a, e = ip[r[0]], ip[r[-1] + 1]
    idx = X["indices"][a:e] if contiguous else np.concatenate([X["indices"][ip[i]:ip[i + 1]] for i in r])
    detected = np.bincount(idx, minlength=ng) > 0   # gene has >= 1 nonzero count in the batch
    rows.append({"DATASET": d, "batch": bt, "cells": len(r), "mask1": int(mask.sum()),
                 "detected": int(detected.sum()),
                 "mask0_but_detected": int((~mask & detected).sum()),
                 "mask1_but_all_zero": int((mask & ~detected).sum())})
print(pd.DataFrame(rows).to_string(index=False))
