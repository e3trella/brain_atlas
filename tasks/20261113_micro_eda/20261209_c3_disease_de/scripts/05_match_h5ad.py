# 05_match_h5ad.py: inspection only. Matches the C3 cells (results/c3_cells.csv) to the measured snRNA h5ad, summarises
# the per-batch gene masks in uns, and writes the h5ad total counts of every matched C3 cell
# (results/c3_cells_h5ad_totals.csv) to compare with the Seurat counts used by 01-02.
import h5py
import numpy as np
import pandas as pd

H5 = "data/processed/Atlas_20260721/merged_rna.h5ad"
TD = "tasks/20261113_micro_eda/20261209_c3_disease_de"
NOISE = ["CD1C", "OLIG3", "RMP24P1", "RLN3", "MT1B", "MT1IP", "CLDN25", "FGFBP1", "GLYCAM1", "SNORD4A", "KCNA6",
         "SNORA74A", "MIR325", "HES3", "KRT25", "HOXC9", "HOXB9", "CCL11", "PTPRCAP"]


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a])


f = h5py.File(H5, "r")
X = f["X"]
print("X/data chunks", X["data"].chunks, "compression", X["data"].compression, "nnz", X["indptr"][-1])
obs_names = dec(f["obs"]["_index"][:])
genes = dec(f["var"]["_index"][:])
ft = f["var"]["feature_types"]
print("feature_types:", pd.Series(dec(ft["categories"][:])[ft["codes"][:]] if isinstance(ft, h5py.Group) else dec(ft[:])).value_counts().to_dict())

c3 = pd.read_csv(f"{TD}/results/c3_cells.csv")
pos = pd.Series(np.arange(len(obs_names)), index=obs_names)
c3["row"] = pos.reindex(c3["cell"]).values
c3["matched"] = c3["row"].notna()
print("\nC3 cells matched in h5ad, by modality:")
print(c3.groupby("DATA_MODALITY")["matched"].agg(["size", "sum"]))
print("\nunmatched C3 cells by dataset:")
print(c3[~c3.matched].groupby(["DATASET", "DATA_MODALITY"]).size())

# Gene masks
mk = [k for k in f["uns"].keys() if k.startswith("mask_")]
m0 = f["uns"][mk[0]]
print(f"\n{len(mk)} masks; example {mk[0]}: type {type(m0).__name__}",
      getattr(m0, "shape", None), getattr(m0, "dtype", None))
masks = {k[5:]: np.asarray(f["uns"][k][()]).ravel() for k in mk}
lens = {len(v) for v in masks.values()}
print("mask lengths:", lens, "values:", np.unique(np.concatenate(list(masks.values()))))
b2d = c3.drop_duplicates("batch").set_index("batch")["DATASET"]
rows = []
for b, d in b2d.items():
    m = masks.get(b)
    rows.append({"batch": b, "DATASET": d, "has_mask": m is not None,
                 "genes_measured": int((m > 0).sum()) if m is not None else np.nan,
                 "noise_genes_measured": int(sum(m[genes == g][0] > 0 for g in NOISE)) if m is not None else np.nan})
mt = pd.DataFrame(rows)
print("\ngenes measured per batch (mask > 0), by dataset:")
print(mt.groupby("DATASET").agg(batches=("batch", "size"), has_mask=("has_mask", "sum"),
                                genes_min=("genes_measured", "min"), genes_max=("genes_measured", "max"),
                                noise_measured_max=("noise_genes_measured", "max")).to_string())
# Are masks identical within each dataset?
for d, sub in mt[mt.has_mask].groupby("DATASET"):
    ms = np.stack([masks[b] for b in sub.batch])
    if not (ms == ms[0]).all():
        print("masks differ within", d, ": genes measured in some but not all batches:",
              int(((ms > 0).any(0) & ~(ms > 0).all(0)).sum()))

# Counts of matched C3 cells: per-sample totals and noise-gene means
m = c3[c3.matched].copy()
m["row"] = m["row"].astype(int)
m = m.sort_values("row")
ip = X["indptr"]
gi = {g: i for i, g in enumerate(genes)}
noise_idx = np.array([gi[g] for g in NOISE if g in gi])
tot, noise_sum = [], np.zeros(len(noise_idx))
for r in m["row"].to_numpy():
    a, b = ip[r], ip[r + 1]
    d = X["data"][a:b]; ix = X["indices"][a:b]
    tot.append(d.sum())
    s = pd.Series(d, index=ix)
    noise_sum += s.reindex(noise_idx, fill_value=0).to_numpy()
m["h5ad_total"] = tot
print("\nnoise genes, mean count per matched C3 cell in h5ad:")
print(dict(zip([g for g in NOISE if g in gi], np.round(noise_sum / len(m), 3))))
print("\ncell total counts: h5ad vs metadata nCount_RNA, by modality (median ratio, fraction identical):")
m["ratio"] = m["h5ad_total"] / m["nCount_RNA"]
print(m.groupby("DATA_MODALITY").agg(cells=("cell", "size"), median_ratio=("ratio", "median"),
                                      frac_identical=("ratio", lambda r: float(np.mean(np.isclose(r, 1))))))
m[["cell", "batch", "DATASET", "DATA_MODALITY", "nCount_RNA", "h5ad_total"]].to_csv(
    f"{TD}/results/c3_cells_h5ad_totals.csv", index=False)
