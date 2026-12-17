# Structure of the measured ATAC matrix and how it lines up with the MIDAS ATAC and the annotation (printed only).
import h5py
import numpy as np
import pandas as pd

from src.utils import read_config

cfg = read_config(__file__)


def read_index(g):
    return g[g.attrs.get("_index", "_index")][:].astype(str)


def describe(path):
    print(f"\n=== {path}")
    with h5py.File(path, "r") as f:
        print("keys:", list(f.keys()))
        print("obs columns:", list(f["obs"].keys())[:40])
        X = f["X"]
        print("X:", dict(X.attrs), "nnz" if isinstance(X, h5py.Group) else "", X["data"].shape if isinstance(X, h5py.Group) else X.shape)
        if isinstance(X, h5py.Group):
            d = X["data"][:1_000_000]
            v, c = np.unique(d, return_counts=True)
            print("value counts in first 1e6 nnz:", dict(zip(v[:10].tolist(), c[:10].tolist())), "max", d.max())
        cells = read_index(f["obs"])
        peaks = read_index(f["var"])
        print("cells", len(cells), "first", cells[:3], "peaks", len(peaks), "first", peaks[:3])
        batch = f["obs"]["batch"]
        if isinstance(batch, h5py.Group):
            b = batch["categories"][:].astype(str)[batch["codes"][:]]
        else:
            b = batch[:].astype(str)
        uns = list(f["uns"].keys()) if "uns" in f else []
        print("uns keys (first 10):", uns[:10], "n", len(uns))
    return cells, peaks, b


m_cells, m_peaks, m_batch = describe(cfg["atac_measured"])
p_cells, p_peaks, _ = describe(cfg["atac_midas"])
print("\npeaks identical, same order:", len(m_peaks) == len(p_peaks) and (m_peaks == p_peaks).all(),
      "| shared peaks:", len(set(m_peaks) & set(p_peaks)))

ann = pd.read_csv(cfg["annotation"], usecols=["Unnamed: 0", "batch", cfg["label_col"]]).rename(columns={"Unnamed: 0": "cell"})
ann["cell"] = ann["cell"].str.replace('""', '"')
print("annotation cells", len(ann), "== MIDAS order:", (ann["cell"].values == p_cells).all())
inm = pd.Series(m_cells).isin(set(ann["cell"]))
print(f"measured cells in annotation: {inm.sum()} / {len(m_cells)}")
ann["has_atac"] = ann["cell"].isin(set(m_cells))

meta = pd.read_excel(cfg["sample_sheet"], sheet_name=0)
meta = meta[meta["Enrollment"] == "Y"][["batch", "DATASET", "DISEASE", "DATA_MODALITY"]]
a = ann.merge(meta, on="batch", how="left")
t = a[a["has_atac"]].groupby(["DATASET", "DATA_MODALITY", "DISEASE"]).agg(cells=("cell", "size"), samples=("batch", "nunique"))
print("\ncells with measured ATAC by dataset:\n", t.to_string())
print("\nall cells by modality:\n", a.groupby("DATA_MODALITY").agg(cells=("cell", "size"), samples=("batch", "nunique"), with_atac=("has_atac", "sum")).to_string())
c = a.groupby([cfg["label_col"], "DATA_MODALITY"]).size().unstack(fill_value=0)
c["with_atac"] = a[a["has_atac"]].groupby(cfg["label_col"]).size().reindex(c.index, fill_value=0)
print("\ncells per class x modality:\n", c.sort_values("with_atac", ascending=False).to_string())
