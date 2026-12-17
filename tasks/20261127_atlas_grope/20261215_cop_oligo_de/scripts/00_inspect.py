# 00_inspect.py: structure of the measured ATAC h5ad and COP / Oligodendrocyte cells per sample (printed only).
import h5py
import numpy as np
import pandas as pd

from src.utils import read_config

cfg = read_config(__file__)
pd.set_option("display.width", 220, "display.max_rows", 300)

for key in ["atac", "atac_measured"]:
    with h5py.File(cfg[key], "r") as f:
        print(f"== {key}: {cfg[key]}")
        print("top-level:", list(f.keys()))
        X = f["X"]
        print("X:", dict(X.attrs) if isinstance(X, h5py.Group) else X.shape,
              "dtype", X["data"].dtype if isinstance(X, h5py.Group) else X.dtype)
        if isinstance(X, h5py.Group):
            d = X["data"][: 200000]
            print("first 200k values: unique (up to 10)", np.unique(d)[:10], "max", d.max())
        idx = f["var/_index"][:5]
        print("var n", f["var/_index"].shape, "first", [v.decode() for v in idx])
        print("obs n", f["obs/_index"].shape, "obs cols", list(f["obs"].keys())[:30])
        print("layers:", list(f["layers"].keys()) if "layers" in f else None)

with h5py.File(cfg["atac"], "r") as f, h5py.File(cfg["atac_measured"], "r") as g:
    a, b = f["var/_index"][:], g["var/_index"][:]
    print("same peaks in x_bc and measured ATAC:", len(a) == len(b) and bool((a == b).all()),
          "; measured peaks in x_bc:", np.isin(b, a).sum(), "/", len(b))
    meas_cells = pd.Index([c.decode() for c in g["obs/_index"][:]])

lab = cfg["label_col"]
ann = pd.read_csv(cfg["annotation"], index_col=0)
print("annotation cols:", list(ann.columns))
ann = ann[ann[lab].isin([cfg["cop"], cfg["oligo"]])].copy()
ann["ct"] = np.where(ann[lab] == cfg["cop"], "COP", "Oligo")
ann["has_atac"] = ann.index.isin(meas_cells)
xl = pd.read_excel(cfg["sample_sheet"], sheet_name=0)
xl = xl[xl.Enrollment == "Y"].set_index("batch")[cfg["sample_cols"]]

n = ann.groupby(["batch", "ct"]).size().unstack(fill_value=0)
na = ann[ann.has_atac].groupby(["batch", "ct"]).size().unstack(fill_value=0).add_suffix("_atac")
n = n.join(na).fillna(0).astype(int).join(xl)
print("\ncells:", ann.ct.value_counts().to_dict(), "with measured ATAC:", ann[ann.has_atac].ct.value_counts().to_dict())
for k in [10, 20, 50]:
    both = (n.COP >= k) & (n.Oligo >= k)
    botha = (n.COP_atac >= k) & (n.Oligo_atac >= k)
    print(f"samples with >= {k} COP and >= {k} Oligo: {both.sum()}; with measured ATAC: {botha.sum()}")
print("\nCOP cells per sample quantiles:", n.COP.quantile([0, .1, .25, .5, .75, .9, 1]).to_dict())
print("\nby DATA_MODALITY:\n", n.groupby("DATA_MODALITY")[["COP", "Oligo", "COP_atac", "Oligo_atac"]].sum())
print("\nby DISEASE (samples with >= 20 COP and Oligo):\n",
      n[(n.COP >= 20) & (n.Oligo >= 20)].groupby("DISEASE").size())
print("\nby DATASET (samples with >= 20 COP_atac and Oligo_atac):\n",
      n[(n.COP_atac >= 20) & (n.Oligo_atac >= 20)].groupby(["DATASET", "DISEASE"]).size())
print("\nCOP fraction of COP+Oligo by DATASET:\n",
      n.groupby("DATASET")[["COP", "Oligo"]].sum().assign(frac=lambda d: (d.COP / (d.COP + d.Oligo)).round(3)))
