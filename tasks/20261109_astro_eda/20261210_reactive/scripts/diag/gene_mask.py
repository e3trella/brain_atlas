# Gene masks of the measured RNA (uns/mask_<batch> in merged_rna.h5ad, 1 = gene measured in that sample) for the astrocyte samples
# -> results/diag/gene_mask.csv.gz (genes x samples, 0/1). Does not read X.
import os

import h5py
import pandas as pd
import yaml

from src.utils import task_dir

td = os.path.dirname(task_dir(__file__))  # this script sits in scripts/diag/
cfg = yaml.safe_load(open(os.path.join(td, "config.yaml")))
out = os.path.join(td, "results", "diag")
os.makedirs(out, exist_ok=True)

f = h5py.File(cfg["measured_h5ad"], "r")
genes = f["var/_index"][:].astype(str)
keys = [k for k in f["uns"].keys() if k.startswith("mask_")]
print(f"genes {len(genes)}, mask entries {len(keys)}")
m = pd.DataFrame({k.removeprefix("mask_"): f["uns"][k][:] for k in keys}, index=genes)
print("values:", sorted(pd.unique(m.values.ravel()))[:5], " shape", m.shape)
m.astype("int8").to_csv(os.path.join(out, "gene_mask.csv.gz"))
