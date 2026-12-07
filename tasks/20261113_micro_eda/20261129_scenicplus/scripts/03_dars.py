# DARs of each subtype against all other sampled cells, chi-square on open / closed cell counts (as in
# tasks/20261127_atlas_grope). Check only: DAR numbers follow ATAC depth, so DARs are not used as SCENIC+ region sets.
# Input: results/gex.h5ad (sampled cells), results/export/atac_counts.h5.
# Output: results/tables/dar_all_tested.csv.gz; DAR counts per subtype and log2fc threshold (printed)
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import read_h5ad
from scipy.stats import chi2

from src.utils import read_config, task_dir

cfg = read_config(__file__)
lab = cfg["label_col"]
res = task_dir(__file__) / "results"
(res / "tables").mkdir(exist_ok=True)


def bh(p):
    n = len(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


obs = read_h5ad(res / "gex.h5ad", backed="r").obs
with h5py.File(res / "export" / "atac_counts.h5") as f:
    shape = tuple(int(v) for v in f["shape"][:])
    atac = sp.csc_matrix((f["x"][:] > 0, f["i"][:], f["p"][:]), shape=shape, dtype=np.float32)
    peaks, cells = f["rownames"].asstr()[:], f["colnames"].asstr()[:]
atac = atac[:, pd.Index(cells).get_indexer(obs.index)]
regions = pd.Index(peaks).str.replace(r"^([^-]+)-", r"\1:", regex=True)   # chr1-100-200 -> chr1:100-200

subtypes = sorted(obs[lab].unique())
codes = pd.Categorical(obs[lab], categories=subtypes).codes
onehot = sp.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), len(subtypes)))
G = np.asarray((sp.csr_matrix(atac) @ onehot).todense()).T        # subtypes x peaks: cells with the peak open
n_k = np.asarray(onehot.sum(0)).ravel()
N, tot = len(codes), G.sum(0)
da = []
for k, c in enumerate(subtypes):
    a, n1, n2 = G[k], n_k[k], N - n_k[k]
    b = tot - a
    p1, p2 = a / n1, b / n2
    t = np.maximum(p1, p2) >= cfg["min_pct"]
    a_, b_, c_, d_ = a[t], b[t], n1 - a[t], n2 - b[t]
    stat = N * (a_ * d_ - b_ * c_) ** 2 / (n1 * n2 * (a_ + b_) * (c_ + d_))
    pval = chi2.sf(stat, 1)
    da.append(pd.DataFrame({lab: c, "region": regions[t], "pct_in": p1[t], "pct_out": p2[t],
                            "log2fc": np.log2((p1[t] + cfg["pseudo"]) / (p2[t] + cfg["pseudo"])),
                            "pval": pval, "padj": bh(pval)}))
da = pd.concat(da)
da.to_csv(res / "tables" / "dar_all_tested.csv.gz", index=False)

sig = da[da.padj < cfg["padj"]]
depth = pd.Series(np.diff(atac.indptr), index=obs.index).groupby(obs[lab]).median()
print("DARs (padj < {}) per subtype by log2fc threshold; median open peaks per cell".format(cfg["padj"]))
print(pd.DataFrame({f"log2fc>={t}": sig[sig.log2fc >= t].groupby(lab).size() for t in [0.25, 0.5, 0.585, 1]}
                   ).reindex(subtypes).fillna(0).astype(int).assign(median_open_peaks=depth).to_string())

