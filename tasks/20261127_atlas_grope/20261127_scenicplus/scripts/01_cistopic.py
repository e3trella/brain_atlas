# Downsample cells, build the pycisTopic object from the MIDAS binary ATAC, run LDA models, select one, and write
# the inputs of the SCENIC+ snakemake pipeline: cistopic_obj.pkl, gex.h5ad, region_sets/.
# Run with the SCENIC+ environment (config `python`). Optional argument --test: few cells, small models.
import pickle
import sys
import time

import anndata as ad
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
out = td / ("results_test" if test else "results")
(out / "models").mkdir(parents=True, exist_ok=True)
lab = cfg["label_col"]
n_per = 20 if test else cfg["n_per_cluster"]
n_topics = [5, 10] if test else cfg["n_topics"]
n_iter = 10 if test else cfg["n_iter"]
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:8.1f}s] {msg}", flush=True)


# ---------- cells ----------
atac = ad.read_h5ad(cfg["sub_atac"])
obs = atac.obs[~atac.obs[lab].isin(cfg["exclude"])]
cells = (obs.groupby(lab, observed=True, group_keys=False)
         .apply(lambda d: d.sample(min(len(d), n_per), random_state=cfg["seed"])).index)
atac = atac[cells].copy()
atac.obs[lab] = atac.obs[lab].astype(str)
log(f"{atac.n_obs} cells, {atac.obs[lab].nunique()} clusters")

rna = ad.read_h5ad(cfg["sub_rna"])[cells].copy()
rna.X = rna.X.astype(np.float32)
rna.raw = rna                         # SCENIC+ reads counts from .raw by default
rna.obs[lab] = rna.obs[lab].astype(str)
rna.write_h5ad(out / "gex.h5ad")
log(f"GEX written: {rna.shape}")

# ---------- cisTopic object ----------
cto = create_cistopic_object(
    sp.csr_matrix(atac.X.T), cell_names=list(atac.obs_names), region_names=list(atac.var_names),
    tag_cells=False, project="atlas")     # keep cell names identical to GEX
cto.add_cell_data(atac.obs[[lab, "batch", "has_atac"]].astype({"has_atac": str}))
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

# ---------- region sets ----------
def write_bed(regions, path):
    r = pd.Series(list(regions)).str.extract(r"^(.+):(\d+)-(\d+)$")
    r.to_csv(path, sep="\t", header=False, index=False)


def safe(name):
    return name.replace(" ", "_").replace("/", "_")


rs = out / "region_sets"
for sub, kw in [("Topics_otsu", dict(method="otsu")),
                ("Topics_top_3k", dict(method="ntop", ntop=cfg["ntop_regions"]))]:
    (rs / sub).mkdir(parents=True, exist_ok=True)
    for topic, df in binarize_topics(cto, target="region", **kw).items():
        write_bed(df.index, rs / sub / f"{topic}.bed")
(rs / "DARs_cluster").mkdir(parents=True, exist_ok=True)
da = pd.read_csv(cfg["da_marker_peaks"])
for c, d in da[da.cluster.isin(set(atac.obs[lab]))].groupby("cluster"):
    d = d.sort_values("log2fc", ascending=False).head(cfg["max_dar_per_cluster"])
    write_bed(d.peak.str.replace(r"^(chr[^-]+)-", r"\1:", regex=True), rs / "DARs_cluster" / f"{safe(c)}.bed")
log({sub.name: len(list(sub.glob("*.bed"))) for sub in rs.iterdir()})
log("done")
