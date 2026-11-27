# Time the pycisTopic Gibbs LDA on a medium sample to choose cell numbers, topic numbers and iterations.
# 100 cells per cluster, 30 and 60 topics, 20 and 40 iterations; prints seconds per model.
import time

import anndata as ad
import scipy.sparse as sp
from pycisTopic.cistopic_class import create_cistopic_object
from pycisTopic.lda_models import run_cgs_model

from src.utils import read_config

cfg = read_config(__file__)
lab = cfg["label_col"]
atac = ad.read_h5ad(cfg["sub_atac"])
obs = atac.obs[~atac.obs[lab].isin(cfg["exclude"])]
cells = (obs.groupby(lab, observed=True, group_keys=False)
         .apply(lambda d: d.sample(min(len(d), 100), random_state=cfg["seed"])).index)
atac = atac[cells].copy()
cto = create_cistopic_object(sp.csr_matrix(atac.X.T), cell_names=list(atac.obs_names),
                             region_names=list(atac.var_names), tag_cells=False)
X = sp.csr_matrix(cto.binary_matrix.transpose())
print(f"{X.shape[0]} cells, {X.nnz} tokens", flush=True)
for k, it in [(30, 20), (30, 40), (60, 20)]:
    t = time.time()
    run_cgs_model._function(X, n_topics=k, cell_names=cto.cell_names, region_names=cto.region_names, n_iter=it,
                            random_state=1, alpha=50, alpha_by_topic=True, eta=0.1, eta_by_topic=False,
                            top_topics_coh=5, save_path=None)
    print(f"topics {k} iter {it}: {time.time() - t:.0f} s", flush=True)
