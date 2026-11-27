# Sample up to n_per_cluster cells per cluster and extract their MIDAS ATAC and RNA rows.
# Output: results/sub_atac.h5ad (binary peaks), results/sub_rna.h5ad (counts), results/sub_cells.csv
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.utils import read_config, task_dir

cfg = read_config(__file__)
out = task_dir(__file__) / "results"
out.mkdir(exist_ok=True)
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


def read_index(g):
    return g[g.attrs.get("_index", "_index")][:].astype(str)


def read_rows(path, rows, binary):
    """CSR rows (sorted indices) of the h5ad X, read row by row from the uncompressed datasets."""
    with h5py.File(path, "r") as f:
        X = f["X"]
        n_var = X.attrs["shape"][1]
        indptr = X["indptr"][:]
        idx, dat, ptr = [], [], [0]
        for i, r in enumerate(rows):
            a, b = indptr[r], indptr[r + 1]
            idx.append(X["indices"][a:b])
            dat.append(np.ones(b - a, np.int32) if binary else X["data"][a:b])
            ptr.append(ptr[-1] + b - a)
            if (i + 1) % 10000 == 0:
                log(f"{path.split('/')[-1]}: {i + 1} / {len(rows)} rows")
        var = read_index(f["var"])
    m = sp.csr_matrix((np.concatenate(dat), np.concatenate(idx), np.array(ptr)), shape=(len(rows), n_var))
    return m, var


ann = pd.read_csv(cfg["annotation"]).rename(columns={"Unnamed: 0": "cell"})
with h5py.File(cfg["atac"], "r") as f:
    atac_cells = read_index(f["obs"])
with h5py.File(cfg["rna"], "r") as f:
    rna_cells = read_index(f["obs"])
assert (atac_cells == rna_cells).all(), "ATAC and RNA h5ad have different cell order"
assert (atac_cells == ann["cell"].values).all(), "annotation order differs from h5ad"
with h5py.File(cfg["atac_measured"], "r") as f:
    ann["has_atac"] = pd.Index(ann["cell"]).isin(read_index(f["obs"]))
ann["row"] = np.arange(len(ann))
log("metadata read")

lab = cfg["label_col"]
n = ann[lab].value_counts()
keep = n.index[n >= cfg["min_cells"]]
log(f"dropped clusters (< {cfg['min_cells']} cells): {dict(n[n < cfg['min_cells']])}")
sub = (ann[ann[lab].isin(keep)]
       .groupby(lab, group_keys=False)
       .apply(lambda d: d.sample(min(len(d), cfg["n_per_cluster"]), random_state=cfg["seed"]))
       .sort_values("row"))
log(f"sampled {len(sub)} cells from {sub[lab].nunique()} clusters")

obs = sub.set_index("cell")[["batch", lab, "supercluster_scanvi", "scanvi_score", "has_atac"]]
obs[lab] = obs[lab].astype("category")
rows = sub["row"].values

X, var = read_rows(cfg["atac"], rows, binary=True)
ad.AnnData(X, obs=obs, var=pd.DataFrame(index=var)).write_h5ad(out / "sub_atac.h5ad")
log(f"ATAC written: {X.shape}, median peaks/cell {np.median(np.diff(X.indptr))}")
X, var = read_rows(cfg["rna"], rows, binary=False)
ad.AnnData(X, obs=obs, var=pd.DataFrame(index=var)).write_h5ad(out / "sub_rna.h5ad")
log(f"RNA written: {X.shape}")

tab = obs.groupby(lab, observed=True).agg(n_total=(lab, lambda s: n[s.name]), n_sampled=("batch", "size"),
                                          n_has_atac=("has_atac", "sum"), n_batch=("batch", "nunique"))
tab.to_csv(out / "sub_cells.csv")
print(tab.to_string())
log("done")
