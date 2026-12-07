# Build the GEX AnnData and the pycisTopic object from the exported counts, run LDA models, select one, and write
# inputs of the SCENIC+ snakemake pipeline: results/gex.h5ad, results/cistopic_obj.pkl, results/region_sets/Topics_*.
# DAR region sets are written by 03_dars.py.
# Run with the SCENIC+ environment (config `python`). Optional argument --test: few cells, small models.
import pickle
import sys
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pycisTopic.cistopic_class import create_cistopic_object
from pycisTopic.lda_models import evaluate_models, run_cgs_models
from pycisTopic.topic_binarization import binarize_topics

from src.utils import read_config, task_dir

cfg = read_config(__file__)
test = "--test" in sys.argv
td = task_dir(__file__)
exp = td / "results" / "export"
out = td / ("results_test" if test else "results")
(out / "models").mkdir(parents=True, exist_ok=True)
lab = cfg["label_col"]
n_topics = [5, 10] if test else cfg["n_topics"]
n_iter = 10 if test else cfg["n_iter"]
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:8.1f}s] {msg}", flush=True)


def read_sparse(path):
    """features x cells CSC matrix written by 01_export.R, with row and column names"""
    with h5py.File(path) as f:
        shape = tuple(int(v) for v in f["shape"][:])
        m = sp.csc_matrix((f["x"][:].astype(np.float32), f["i"][:], f["p"][:]), shape=shape)
        return m, f["rownames"].asstr()[:], f["colnames"].asstr()[:]


# ---------- cells ----------
obs = pd.read_csv(exp / "cells.csv", index_col="cell")
if test:
    obs = obs.groupby(lab, group_keys=False).apply(lambda d: d.sample(min(len(d), 20), random_state=cfg["seed"]))

rna, genes, rna_cells = read_sparse(exp / "rna_counts.h5")
atac, peaks, atac_cells = read_sparse(exp / "atac_counts.h5")
assert list(rna_cells) == list(atac_cells)
idx = pd.Index(rna_cells).get_indexer(obs.index)
assert (idx >= 0).all()
rna, atac = rna[:, idx], atac[:, idx]
regions = pd.Index(peaks).str.replace(r"^([^-]+)-", r"\1:", regex=True)   # chr1-100-200 -> chr1:100-200
log(f"{len(obs)} cells, {obs[lab].nunique()} subtypes; RNA {rna.shape}, ATAC {atac.shape}")

# ---------- GEX ----------
gex = ad.AnnData(X=sp.csr_matrix(rna.T), obs=obs.copy(), var=pd.DataFrame(index=genes))
gex.raw = gex                         # SCENIC+ reads counts from .raw by default
gex.write_h5ad(out / "gex.h5ad")
log("GEX written")

# ---------- cisTopic object ----------
cto = create_cistopic_object(sp.csr_matrix(atac.astype(np.int32)), cell_names=list(obs.index), region_names=list(regions),
                             tag_cells=False, project="micro")   # keep cell names identical to GEX
cto.add_cell_data(obs[[lab, "batch", "DATASET", "DISEASE", "DATA_MODALITY"]])
log(f"cisTopic object: {len(cto.cell_names)} cells x {len(cto.region_names)} regions")

# ---------- LDA ----------
models = run_cgs_models(cto, n_topics=n_topics, n_cpu=len(n_topics), n_iter=n_iter,
                        random_state=cfg["seed"], save_path=None)
with open(out / "models" / "lda_models.pkl", "wb") as f:
    pickle.dump(models, f)
log("LDA models done")
model = evaluate_models(models, select_model=None, return_model=True, plot_metrics=False,
                        save=str(out / "models" / "model_selection.png"))
cto.add_LDA_model(model)
log(f"selected model: {model.n_topic} topics")
with open(out / "cistopic_obj.pkl", "wb") as f:
    pickle.dump(cto, f)

# ---------- topic region sets ----------
def write_bed(r, path):
    pd.Series(list(r)).str.extract(r"^(.+):(\d+)-(\d+)$").to_csv(path, sep="\t", header=False, index=False)


rs = out / "region_sets"
for sub, kw in [("Topics_otsu", dict(method="otsu")),
                ("Topics_top_3k", dict(method="ntop", ntop=cfg["ntop_regions"]))]:
    (rs / sub).mkdir(parents=True, exist_ok=True)
    for topic, df in binarize_topics(cto, target="region", **kw).items():
        write_bed(df.index, rs / sub / f"{topic}.bed")
log({sub.name: len(list(sub.glob("*.bed"))) for sub in rs.iterdir()})
log("done")
