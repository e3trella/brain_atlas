# Print the structure of the MIDAS RNA / ATAC h5ad files, the measured ATAC, and the cell annotation (summaries only).
# Each step prints the time and the seconds since the previous step. Run with `python -u` so the log is not buffered.
import time
from datetime import datetime

import h5py
import numpy as np
import pandas as pd

files = {
    "rna_midas": "data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad",
    "atac_midas": "data/processed/Atlas_20260721/output/atac/atac_midas_epoch2000.h5ad",
    "atac_measured": "data/processed/Atlas_20260721/merged_atac.h5ad",
}

_last = time.time()


def step(label):
    global _last
    now = time.time()
    print(f"[{datetime.now():%H:%M:%S} +{now - _last:.1f}s] done: {label}")
    _last = now


def col_names(g):
    return [k for k in g.keys() if k not in ("_index",)]


def read_index(g):
    key = g.attrs.get("_index", "_index")
    return g[key][:].astype(str)


step("imports")
for name, path in files.items():
    print(f"\n===== {name}: {path}")
    with h5py.File(path, "r") as f:
        print("top-level:", list(f.keys()))
        step(f"{name} open")
        X = f["X"]
        if isinstance(X, h5py.Group):
            print("X: sparse", X.attrs.get("encoding-type"), "shape", X.attrs["shape"], "dtype", X["data"].dtype,
                  "nnz", X["data"].shape[0])
            indptr = X["indptr"][: 2001]
            data = X["data"][: indptr[-1]]
            print("first 2000 cells: nnz/cell median", np.median(np.diff(indptr)),
                  "data quantiles", np.quantile(data, [0, 0.01, 0.5, 0.99, 1]) if len(data) else None,
                  "frac integer", np.mean(data == np.round(data)) if len(data) else None)
        else:
            print("X: dense shape", X.shape, "dtype", X.dtype)
            sub = X[:200, :]
            print("first 200 cells: quantiles", np.quantile(sub, [0, 0.01, 0.5, 0.99, 1]), "frac zero", np.mean(sub == 0))
        step(f"{name} X summary")
        obs = f["obs"]
        print("obs columns:", col_names(obs))
        idx = read_index(obs)
        print("n_obs", len(idx), "first cells", idx[:3])
        step(f"{name} obs index")
        var = f["var"]
        vidx = read_index(var)
        print("var columns:", col_names(var), "n_var", len(vidx), "first features", vidx[:3])
        for k in ("obsm", "layers", "uns"):
            if k in f:
                print(k, list(f[k].keys())[:20])
        step(f"{name} var index and keys")

print("\n===== annotation")
ann = pd.read_csv("data/metadata/cell_annotations_consensus95.csv.gz")
step("read annotation csv")
print(ann.shape)
print(ann.dtypes)
print(ann.head(3).to_string())
ann = ann.rename(columns={"Unnamed: 0": "cell"})
print(ann["supercluster_consensus"].value_counts(dropna=False).to_string())
print(pd.crosstab(ann["supercluster_scanvi"], ann["supercluster_consensus"]).to_string())
step("value counts and crosstab")

# Which cells have measured ATAC: compare cell names and batches with merged_atac.h5ad
with h5py.File(files["atac_measured"], "r") as f:
    m_cells = read_index(f["obs"])
    m_batch = pd.Series(f["obs"]["batch"]["codes"][:]).map(
        dict(enumerate(f["obs"]["batch"]["categories"][:].astype(str))))
step("read measured ATAC obs")
print("measured ATAC batches", m_batch.nunique(), "in annotation batches", np.isin(m_batch.unique(), ann["batch"].unique()).sum())
step("batch overlap")
# pandas hash lookup; np.isin falls back to a Python loop over ar2 when either array has object dtype
print("measured ATAC cell names found in annotation:", pd.Index(m_cells).isin(ann["cell"]).sum(), "of", len(m_cells))
step("cell name overlap (pd.Index.isin)")
in_b = ann["batch"].isin(m_batch.unique())
print("annotation cells in measured-ATAC batches:", in_b.sum())
print("example annotation names in those batches:", ann.loc[in_b, "cell"].head(3).tolist())
print("example measured names:", m_cells[:3].tolist())
step("examples")
