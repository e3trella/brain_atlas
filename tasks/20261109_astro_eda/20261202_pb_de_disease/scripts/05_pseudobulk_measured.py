# 05_pseudobulk_measured.py (bg): pseudobulk of the measured RNA counts (merged_rna.h5ad, X = raw counts, cells x genes CSR)
# for the astrocytes in results/astro_cells.csv.gz (written by 04_export_cells.R): per sample (all) and per sample x level1.
# Cells without measured RNA (snATAC-only samples) are not in the h5ad and are left out.
import os

import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from src.utils import read_config, task_dir

cfg = read_config(__file__)
td = task_dir(__file__)
out = os.path.join(td, "results", "measured")
os.makedirs(out, exist_ok=True)

f = h5py.File(cfg["measured_h5ad"], "r")
obs = pd.Index(f["obs/_index"][:].astype(str))
genes = f["var/_index"][:].astype(str)
indptr = f["X/indptr"][:]

cells = pd.read_csv(os.path.join(td, "results", "astro_cells.csv.gz"))
cells["row"] = obs.get_indexer(cells["cell"])
print(f"astrocytes {len(cells)}, with measured RNA {(cells.row >= 0).sum()}", flush=True)
cells = cells[cells.row >= 0]
long = pd.concat([cells.assign(pop="all"), cells])
long["group"] = long["batch"] + "|" + long["pop"]
groups = pd.Index(sorted(long["group"].unique()))

cols = []
for i, (b, d) in enumerate(long.groupby("batch")):
    rows = np.sort(d["row"].unique())
    lo, hi = indptr[rows[0]], indptr[rows[-1] + 1]
    ip = indptr[rows[0]: rows[-1] + 2] - lo
    X = sp.csr_matrix((f["X/data"][lo:hi], f["X/indices"][lo:hi], ip), shape=(len(ip) - 1, len(genes)))
    # indicator: cells (rows of the block) x groups of this sample
    G = sp.csr_matrix((np.ones(len(d)), (d["row"].values - rows[0], groups.get_indexer(d["group"]))),
                      shape=(X.shape[0], len(groups)))
    cols.append((G.T @ X).T.tocsc())
    if i % 50 == 0:
        print(f"{i} samples done", flush=True)
counts = sum(cols).tocsc()
assert np.all(counts.data == np.round(counts.data))

scipy.io.mmwrite(os.path.join(out, "pb_counts.mtx"), counts)
pd.Series(genes).to_csv(os.path.join(out, "pb_genes.csv"), index=False, header=["gene"])
gm = long.groupby(["group", "batch", "pop"]).size().rename("n_cells").reset_index().set_index("group").loc[groups].rename_axis("group").reset_index()
gm.to_csv(os.path.join(out, "pb_groups.csv"), index=False)
print(f"genes {counts.shape[0]}, pseudobulk columns {counts.shape[1]}")
print(gm["pop"].value_counts().to_string())
