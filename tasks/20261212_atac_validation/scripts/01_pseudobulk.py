# Pseudobulk per class x DATASET: open-cell counts of the MIDAS ATAC and of the measured ATAC (count > 0), and summed
# measured RNA counts.
# Output: results/pseudobulk/groups.csv, midas_atac.npz, measured_atac.npz, rna_measured.npz (matrix groups x features)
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
ann = pd.read_csv(cfg["annotation"], usecols=["Unnamed: 0", "batch", lab]).rename(columns={"Unnamed: 0": "cell"})
ann["cell"] = ann["cell"].str.replace('""', '"')  # same un-escaping as 00_inspect.py (matches the h5ad names)
meta = pd.read_excel(cfg["sample_sheet"], sheet_name=0)
meta = meta.loc[meta["Enrollment"] == "Y", ["batch", "DATASET", "DATA_MODALITY"]]
ann = ann.merge(meta, on="batch", how="left", validate="many_to_one")
assert ann["DATASET"].notna().all()

keep = ~ann[lab].isin(cfg["drop_classes"])
ann["group"] = -1
grp = ann.loc[keep, [lab, "DATASET", "DATA_MODALITY"]].drop_duplicates().sort_values([lab, "DATASET"]).reset_index(drop=True)
grp["group"] = np.arange(len(grp))
ann.loc[keep, "group"] = ann.loc[keep, [lab, "DATASET"]].merge(grp, on=[lab, "DATASET"], how="left")["group"].values
code_ann = ann["group"].to_numpy(np.int64)
n_grp = len(grp)
log(f"{len(ann)} cells, {n_grp} class x DATASET groups")


def stream(path, row_code, binarize):
    """Sum over the rows of each group (row_code -1 = skip). Returns groups x features, and cells per group."""
    with h5py.File(path, "r") as f:
        X = f["X"]
        n_obs, n_var = X.attrs["shape"]
        assert len(row_code) == n_obs
        indptr = X["indptr"][:]
        acc = np.zeros(n_grp * n_var, np.int64 if binarize else np.float64)
        step = cfg["chunk_rows"]
        for r0 in range(0, n_obs, step):
            r1 = min(r0 + step, n_obs)
            a, b = indptr[r0], indptr[r1]
            idx = X["indices"][a:b].astype(np.int64)
            rc = np.repeat(row_code[r0:r1], np.diff(indptr[r0:r1 + 1]))
            k = rc >= 0
            w = None if binarize else X["data"][a:b][k].astype(np.float64)
            acc += np.bincount(rc[k] * n_var + idx[k], weights=w, minlength=n_grp * n_var).astype(acc.dtype)
            if (r0 // step) % 5 == 0:
                log(f"  {path.split('/')[-1]}: {r1} / {n_obs}")
    n = np.bincount(row_code[row_code >= 0], minlength=n_grp)
    return acc.reshape(n_grp, n_var), n


def code_by_name(path):
    """Group code of each row of an h5ad with its own cell order, matched by cell name (-1 = not annotated)."""
    with h5py.File(path, "r") as f:
        names = read_index(f["obs"])
    pos = pd.Index(ann["cell"]).get_indexer(names)
    log(f"{path}: {len(names)} cells, {np.sum(pos >= 0)} annotated")
    return np.where(pos >= 0, code_ann[np.maximum(pos, 0)], -1)


with h5py.File(cfg["atac_midas"], "r") as f:
    assert (read_index(f["obs"]) == ann["cell"].values).all(), "annotation order differs from the MIDAS h5ad"
    peaks = read_index(f["var"])

# MIDAS ATAC: count cells with measured ATAC separately (recon) from the others
code_meas = code_by_name(cfg["atac_measured"])
has_atac = np.zeros(len(ann), bool)
with h5py.File(cfg["atac_measured"], "r") as f:
    has_atac[pd.Index(ann["cell"]).get_indexer(read_index(f["obs"]))[code_meas >= 0]] = True
for name, sel in [("midas_atac_noatac", ~has_atac), ("midas_atac_hasatac", has_atac)]:
    m, n = stream(cfg["atac_midas"], np.where(sel, code_ann, -1), binarize=True)
    grp[f"n_{name}"] = n
    np.savez_compressed(out / f"{name}.npz", x=m.astype(np.int32))
    log(f"saved {name}")

# measured ATAC: every stored value is a count >= 1, so counting stored entries = cells with the peak open
m, n = stream(cfg["atac_measured"], code_meas, binarize=True)
grp["n_measured_atac"] = n
np.savez_compressed(out / "measured_atac.npz", x=m.astype(np.int32))
log("saved measured_atac")

# measured RNA counts (baseline)
with h5py.File(cfg["rna_measured"], "r") as f:
    genes = read_index(f["var"])
m, n = stream(cfg["rna_measured"], code_by_name(cfg["rna_measured"]), binarize=False)
grp["n_rna_measured"] = n
np.savez_compressed(out / "rna_measured.npz", x=m)
log("saved rna_measured")

grp.to_csv(out / "groups.csv", index=False)
pd.Series(peaks, name="peak").to_csv(out / "peaks.csv", index=False)
pd.Series(genes, name="gene").to_csv(out / "genes.csv", index=False)
print(grp.groupby(lab)[[c for c in grp.columns if c.startswith("n_")]].sum().to_string())
log("done")
