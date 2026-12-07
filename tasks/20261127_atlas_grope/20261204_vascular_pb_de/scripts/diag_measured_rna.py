# Structure of the measured RNA (merged_rna.h5ad) and its overlap with the Vascular cells of the annotation (summaries only).
import h5py
import numpy as np
import pandas as pd

from src.utils import read_config

cfg = read_config(__file__)
path = "data/processed/Atlas_20260721/merged_rna.h5ad"
with h5py.File(path, "r") as f:
    X = f["X"]
    print("keys", list(f.keys()), "X attrs", dict(X.attrs), "dtype", X["data"].dtype)
    ip = X["indptr"][:2001]
    d = X["data"][: ip[-1]]
    print("first 2000 cells: data quantiles", np.quantile(d, [0, 0.5, 0.99, 1]), "frac integer", np.mean(d == np.round(d)))
    o = f["obs"]
    print("obs columns", list(o.keys()), "layers", list(f["layers"].keys()))
    idx = o[o.attrs.get("_index", "_index")][:].astype(str)
    v = f["var"]
    vidx = v[v.attrs.get("_index", "_index")][:].astype(str)
print("n_obs", len(idx), idx[:2], "n_var", len(vidx), vidx[:3])

ann = pd.read_csv(cfg["annotation"], usecols=["Unnamed: 0", "batch", cfg["label_col"]])
vas = ann[ann[cfg["label_col"]] == cfg["cell_type"]]
hit = pd.Index(vas["Unnamed: 0"]).isin(idx)
print("Vascular cells found in merged_rna:", hit.sum(), "of", len(vas))
print("batches of Vascular cells not found:", vas.loc[~hit, "batch"].value_counts().head(30).to_string())
with h5py.File(cfg["rna"], "r") as f:
    g = f["var"]
    midas_genes = g[g.attrs.get("_index", "_index")][:].astype(str)
print("MIDAS genes in merged_rna var:", np.isin(midas_genes, vidx).sum(), "of", len(midas_genes))
