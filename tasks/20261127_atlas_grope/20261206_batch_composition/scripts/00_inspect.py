# Checks before counting (printed only): cell names and batch of the annotation vs the obs of the MIDAS RNA / ATAC h5ad
# files (X is not read), label values, and the join of annotation batches to the sample sheet.
import h5py
import numpy as np
import pandas as pd

from src.utils import read_config

cfg = read_config(__file__)
lab = cfg["label_col"]

ann = pd.read_csv(cfg["annotation"], usecols=["Unnamed: 0", "batch", lab]).rename(columns={"Unnamed: 0": "cell"})
print("annotation:", ann.shape, " NA cell / batch / label:", ann["cell"].isna().sum(), ann["batch"].isna().sum(),
      ann[lab].isna().sum(), " duplicated cell names:", ann["cell"].duplicated().sum())
print("batches:", ann["batch"].nunique(), " labels:", ann[lab].nunique())


def read_obs(path):
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        cells = obs[obs.attrs.get("_index", "_index")][:].astype(str)
        b = obs["batch"]
        batch = b["categories"][:].astype(str)[b["codes"][:]] if isinstance(b, h5py.Group) else b[:].astype(str)
    return cells, batch


for name in ("rna", "atac"):
    cells, batch = read_obs(cfg[name])
    same_n = len(cells) == len(ann)
    print(f"\n{name}: n_obs {len(cells)}, same n as annotation: {same_n}")
    if same_n:
        print("  cell names identical and in the same order:", bool(np.array_equal(cells, ann["cell"].to_numpy(str))))
        print("  batch identical per cell:", bool(np.array_equal(batch, ann["batch"].to_numpy(str))))
    print("  cell names found in annotation (any order):", pd.Index(cells).isin(ann["cell"]).sum())

cnt = ann.groupby("batch").size()
print("\ncells per batch, quantiles:")
print(cnt.quantile([0, 0.05, 0.1, 0.25, 0.5, 0.75, 1]).to_string())
print("10 smallest batches:")
print(cnt.sort_values().head(10).to_string())
print("labels per batch (number of supercluster_consensus with >= 1 cell), quantiles:")
print(ann.groupby("batch")[lab].nunique().quantile([0, 0.25, 0.5, 0.75, 1]).to_string())

xl = pd.read_excel(cfg["sample_sheet"], sheet_name=0)
print("\nsample sheet rows:", len(xl), " Enrollment values:", xl["Enrollment"].value_counts(dropna=False).to_dict())
enr = xl[xl["Enrollment"] == "Y"]
print("columns:", list(xl.columns))
print("enrolled:", len(enr), " duplicated batch:", enr["batch"].duplicated().sum())
ab = set(ann["batch"])
print("annotation batches not enrolled:", sorted(ab - set(enr["batch"])))
print("  of these, in the sheet but Enrollment != Y:", sorted((ab - set(enr["batch"])) & set(xl["batch"])))
print("enrolled batches with no annotated cell:", sorted(set(enr["batch"]) - ab))

m = cnt.rename("n_cells").reset_index().merge(enr[["batch"] + cfg["sample_cols"]], on="batch", how="left")
print("\nbatches / cells per DISEASE x DATA_MODALITY:")
print(m.groupby(["DISEASE", "DATA_MODALITY"], dropna=False)
      .agg(n_batches=("batch", "size"), n_cells=("n_cells", "sum")).to_string())
print("\nAlcohol batches:")
print(m[m["DISEASE"] == "Alcohol"].to_string(index=False))
