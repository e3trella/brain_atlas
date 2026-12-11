# Number of cells with each peak open, per cell class, over all cells of the MIDAS ATAC (binary).
# Output: results/pseudobulk/open_counts.csv.gz (peaks x classes), results/pseudobulk/class_cells.csv
import time

import h5py
import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
out = task_dir(__file__) / "results" / "pseudobulk"
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


def read_index(g):
    return g[g.attrs.get("_index", "_index")][:].astype(str)


lab = cfg["label_col"]
ann = pd.read_csv(cfg["annotation"], usecols=["Unnamed: 0", lab]).rename(columns={"Unnamed: 0": "cell"})
classes = sorted(set(ann[lab]) - set(cfg["drop_classes"]))
code = pd.Categorical(ann[lab], categories=classes).codes.astype(np.int64)  # -1 = dropped class
n_cls = len(classes)
log(f"{len(ann)} cells, {n_cls} classes kept, {np.sum(code < 0)} cells in dropped classes")

with h5py.File(cfg["atac"], "r") as f:
    assert (read_index(f["obs"]) == ann["cell"].values).all(), "annotation order differs from h5ad"
    peaks = read_index(f["var"])
    X = f["X"]
    assert X.attrs["encoding-type"] == "csr_matrix"
    n_obs, n_var = X.attrs["shape"]
    indptr = X["indptr"][:]
    counts = np.zeros(n_cls * n_var, np.int64)
    step = cfg["chunk_rows"]
    for r0 in range(0, n_obs, step):
        r1 = min(r0 + step, n_obs)
        a, b = indptr[r0], indptr[r1]
        idx = X["indices"][a:b]
        row_cls = np.repeat(code[r0:r1], np.diff(indptr[r0:r1 + 1]))
        keep = row_cls >= 0
        counts += np.bincount(row_cls[keep] * n_var + idx[keep], minlength=n_cls * n_var)
        if (r0 // step) % 2 == 0:
            log(f"{r1} / {n_obs} cells")

counts = pd.DataFrame(counts.reshape(n_cls, n_var).T, index=peaks, columns=classes)
counts.index.name = "peak"
counts.to_csv(out / "open_counts.csv.gz")
cells = pd.Series(code[code >= 0]).value_counts().sort_index()
cells = pd.DataFrame({"class": classes, "n_cells": cells.values,
                      "mean_open_peaks_per_cell": counts.sum(0).values / cells.values})
cells.to_csv(out / "class_cells.csv", index=False)
print(cells.to_string(index=False))
log("done")
