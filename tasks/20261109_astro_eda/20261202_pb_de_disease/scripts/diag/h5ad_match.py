# Match astrocytes to the measured RNA h5ad; gene masks per sample; compare measured counts with the Seurat counts layer
# for a few samples (printed only)
import h5py
import numpy as np
import pandas as pd

f = h5py.File("data/processed/Atlas_20260721/merged_rna.h5ad", "r")
obs = pd.Index(f["obs/_index"][:].astype(str))
genes = f["var/_index"][:].astype(str)
cells = pd.read_csv("tasks/20261109_astro_eda/20261202_pb_de_disease/results/astro_cells.csv.gz")
pos = obs.get_indexer(cells["cell"])
print("astro cells:", len(cells), " found in h5ad:", (pos >= 0).sum())
missing = cells.loc[pos < 0]
if len(missing):
    print("missing by batch:\n", missing["batch"].value_counts().head(20))

# gene masks: values and number of measured genes per astro sample
batches = cells.loc[pos >= 0, "batch"].unique()
vals = set()
n_meas = {}
for b in batches:
    m = f[f"uns/mask_{b}"][:]
    vals |= set(np.unique(m).tolist())
    n_meas[b] = int((m > 0).sum())
print("mask values:", sorted(vals))
nm = pd.Series(n_meas, name="n_measured")
sheet = pd.read_excel("data/metadata/2026-11-11_brain_atlas.xlsx", sheet_name=0)
sheet = sheet[sheet["Enrollment"] == "Y"].set_index("batch")
nm = nm.to_frame().join(sheet[["DATASET", "DATA_MODALITY"]])
print(nm.groupby(["DATASET", "DATA_MODALITY"])["n_measured"].agg(["min", "max", "count"]).to_string())

# measured counts in masked-out genes: are they zero?
indptr = f["X/indptr"]
cells["row"] = pos
for b in ["MDD_F1", "GSM7698206_M1_Opioid", "NIH01", "AD_3329"]:
    if b not in n_meas:
        continue
    rows = np.sort(cells.loc[(cells["batch"] == b) & (cells["row"] >= 0), "row"].values)
    lo, hi = indptr[rows.min()], indptr[rows.max() + 1]
    ind = f["X/indices"][lo:hi]
    dat = f["X/data"][lo:hi]
    ip = indptr[rows.min(): rows.max() + 2] - lo
    tot = np.zeros(len(genes))
    for r in rows - rows.min():
        np.add.at(tot, ind[ip[r]:ip[r + 1]], dat[ip[r]:ip[r + 1]])
    m = f[f"uns/mask_{b}"][:] > 0
    print(f"{b}: cells {len(rows)}, measured genes {m.sum()}, counts in measured {tot[m].sum():.0f}, in masked {tot[~m].sum():.0f}")
    pd.Series(tot, index=genes).to_csv(f"tasks/20261109_astro_eda/20261202_pb_de_disease/results/tmp_measured_{b}.csv")
