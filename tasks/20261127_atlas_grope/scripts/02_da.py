# One-vs-rest DA of MIDAS ATAC peaks per cluster, RNA markers of the same cells, and how well the genes near the
# marker peaks of a cluster match the RNA markers of each cluster.
# Inputs: results/sub_atac.h5ad, results/sub_rna.h5ad (from 01_subsample.py)
import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import chi2, hypergeom

from src.utils import read_config, task_dir

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
(res / "tables").mkdir(exist_ok=True)
(res / "plots").mkdir(exist_ok=True)
lab = cfg["label_col"]

# Display order: glia and non-neural, excitatory, inhibitory, heterogeneous
ORDER = ["Oligodendrocyte", "Committed oligodendrocyte precursor", "Oligodendrocyte precursor", "Astrocyte",
         "Bergmann glia", "Ependymal", "Choroid plexus", "Microglia", "T cell", "Vascular", "Fibroblast",
         "Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Deep-layer near-projecting",
         "Deep-layer corticothalamic and 6b", "Extratelencephalic excitatory", "Amygdala excitatory",
         "Hippocampal CA1-3", "Hippocampal CA4", "Hippocampal dentate gyrus", "Thalamic excitatory",
         "Mammillary body", "Upper rhombic lip", "Lower rhombic lip", "MGE interneuron", "CGE interneuron",
         "LAMP5-LHX6 and Chandelier", "Medium spiny neuron", "Eccentric medium spiny neuron",
         "Striatal inhibitory interneurons", "Midbrain-derived inhibitory", "Cerebellar inhibitory",
         "Miscellaneous", "Splatter"]


def bh(p):
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


# ---------- ATAC DA ----------
atac = ad.read_h5ad(res / "sub_atac.h5ad")
clusters = [c for c in ORDER if c in set(atac.obs[lab])] + sorted(set(atac.obs[lab]) - set(ORDER))
codes = pd.Categorical(atac.obs[lab], categories=clusters).codes
onehot = np.zeros((len(codes), len(clusters)))
onehot[np.arange(len(codes)), codes] = 1
G = np.asarray((atac.X.T @ onehot).T)            # clusters x peaks: cells with the peak open
n_k = onehot.sum(0)
N = len(codes)
tot = G.sum(0)
peaks = atac.var_names.str.replace(":", "-").values
annot = pd.read_csv(cfg["peak_annot"]).set_index("peak").reindex(peaks)
assert annot["closest_gene"].notna().mean() > 0.95, "peak names do not match peak_annot"
depth = pd.Series(np.diff(atac.X.indptr), index=atac.obs_names).groupby(atac.obs[lab], observed=True).median()

da = []
for k, c in enumerate(clusters):
    a, n1 = G[k], n_k[k]
    b, n2 = tot - a, N - n_k[k]
    p1, p2 = a / n1, b / n2
    t = np.maximum(p1, p2) >= cfg["min_pct"]
    a_, b_, c_, d_ = a[t], b[t], n1 - a[t], n2 - b[t]
    stat = N * (a_ * d_ - b_ * c_) ** 2 / (n1 * n2 * (a_ + b_) * (c_ + d_))
    pval = chi2.sf(stat, 1)
    da.append(pd.DataFrame({"cluster": c, "peak": peaks[t], "pct_in": p1[t], "pct_out": p2[t],
                            "log2fc": np.log2((p1[t] + cfg["pseudo"]) / (p2[t] + cfg["pseudo"])),
                            "pval": pval, "padj": bh(pval),
                            "closest_gene": annot["closest_gene"].values[t], "distance": annot["distance"].values[t]}))
da = pd.concat(da)
da["sig_up"] = (da.padj < cfg["padj"]) & (da.log2fc >= cfg["log2fc"])
da["sig_down"] = (da.padj < cfg["padj"]) & (da.log2fc <= -cfg["log2fc"])
da.to_csv(res / "tables" / "da_all_tested.csv.gz", index=False)
up = da[da.sig_up].sort_values(["cluster", "log2fc"], ascending=[True, False])
up.to_csv(res / "tables" / "da_marker_peaks.csv.gz", index=False)
print("ATAC DA done", flush=True)

# ---------- RNA markers ----------
rna = ad.read_h5ad(res / "sub_rna.h5ad")
rna.obs[lab] = pd.Categorical(rna.obs[lab], categories=clusters)
sc.pp.normalize_total(rna, target_sum=1e4)
sc.pp.log1p(rna)
sc.tl.rank_genes_groups(rna, lab, method="wilcoxon")
rg = sc.get.rank_genes_groups_df(rna, group=None).rename(columns={"group": "cluster", "names": "gene"})
rg.to_csv(res / "tables" / "rna_markers_all.csv.gz", index=False)
mk = (rg[(rg.pvals_adj < 0.05) & (rg.logfoldchanges >= 1)]
      .sort_values(["cluster", "scores"], ascending=[True, False]).groupby("cluster", observed=True)
      .head(cfg["n_top_genes"]))
markers = {c: set(mk.gene[mk.cluster == c]) for c in clusters}
print("RNA markers done", flush=True)

# ---------- Match: genes near top marker peaks vs RNA markers ----------
universe = set(rna.var_names) & set(annot["closest_gene"].dropna())
near = up[(up.distance <= cfg["max_distance"]) & up.closest_gene.isin(universe)]
peak_genes = {c: set(near[near.cluster == c].head(cfg["n_top_peaks"]).closest_gene) for c in clusters}
M = len(universe)
ov = pd.DataFrame(0.0, index=clusters, columns=clusters)
lp = pd.DataFrame(0.0, index=clusters, columns=clusters)
for i in clusters:
    for j in clusters:
        x, n, K = len(peak_genes[i] & markers[j]), len(peak_genes[i]), len(markers[j] & universe)
        ov.loc[i, j] = x / n if n else np.nan
        lp.loc[i, j] = -np.log10(hypergeom.sf(x - 1, M, K, n)) if n else np.nan
ov.to_csv(res / "tables" / "match_overlap_fraction.csv")
lp.to_csv(res / "tables" / "match_hypergeom_mlog10p.csv")

summ = pd.DataFrame({
    "n_sampled": n_k.astype(int),
    "median_open_peaks_per_cell": depth.reindex(clusters).values,
    "n_tested": da.groupby("cluster").size().reindex(clusters).values,
    "n_up": da.groupby("cluster").sig_up.sum().reindex(clusters).values,
    "n_down": da.groupby("cluster").sig_down.sum().reindex(clusters).values,
    "median_log2fc": da.groupby("cluster").log2fc.median().reindex(clusters).values,
    "n_peak_genes": [len(peak_genes[c]) for c in clusters],
    "n_rna_markers": [len(markers[c]) for c in clusters],
    "overlap_self": [len(peak_genes[c] & markers[c]) for c in clusters],
    "frac_self": [ov.loc[c, c] for c in clusters],
    "best_rna_cluster": lp.idxmax(axis=1).values,
    "self_rank": [int((lp.loc[c] > lp.loc[c, c]).sum()) + 1 for c in clusters],
    "top_peak_genes": [", ".join(near[near.cluster == c].closest_gene.drop_duplicates().head(12)) for c in clusters],
}, index=pd.Index(clusters, name="cluster"))
summ.to_csv(res / "tables" / "summary.csv")
pd.set_option("display.width", 250)
print(summ.drop(columns="top_peak_genes").to_string())
print(summ["top_peak_genes"].to_string())
r = np.corrcoef(np.log(summ.median_open_peaks_per_cell), summ.median_log2fc)[0, 1]
print(f"r(log median open peaks per cell, median log2fc) = {r:.2f}")

# ---------- Plots ----------
def heat(mat, title, fname, cbar, vmax=None):
    fig, ax = plt.subplots(figsize=(13, 11))
    im = ax.imshow(mat.values, cmap="Blues", vmin=0, vmax=vmax, aspect="auto")
    ax.set_xticks(range(mat.shape[1]), mat.columns, rotation=90, fontsize=8)
    ax.set_yticks(range(mat.shape[0]), mat.index, fontsize=8)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.colorbar(im, ax=ax, shrink=0.6, label=cbar)
    ax.set_title(title, loc="left")
    fig.tight_layout()
    fig.savefig(res / "plots" / fname, dpi=150)
    plt.close(fig)


heat(lp.clip(upper=30), "Genes near top ATAC marker peaks (rows) vs RNA markers (columns)",
     "01_match_hypergeom.png", "-log10 p (hypergeometric), capped at 30", vmax=30)
heat(ov, "Fraction of peak genes that are RNA markers", "02_match_overlap_fraction.png", "fraction")

top = up.groupby("cluster").head(5)
top = pd.concat([top[top.cluster == c] for c in clusters])
pct = pd.DataFrame(G[:, pd.Index(peaks).get_indexer(top.peak)] / n_k[:, None], index=clusters).T
pct.index = [f"{g} ({c[:18]})" for g, c in zip(top.closest_gene, top.cluster)]
pct.columns = clusters
fig, ax = plt.subplots(figsize=(12, max(6, len(pct) * 0.13)))
im = ax.imshow(pct.values, cmap="Blues", vmin=0, vmax=1, aspect="auto")
ax.set_xticks(range(len(clusters)), clusters, rotation=90, fontsize=7)
ax.set_yticks(range(len(pct)), pct.index, fontsize=5)
fig.colorbar(im, ax=ax, shrink=0.4, label="fraction of cells with peak open")
ax.set_title("Top 5 marker peaks per cluster (closest gene, cluster)", loc="left")
fig.tight_layout()
fig.savefig(res / "plots" / "03_top_peaks_pct.png", dpi=150)
plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(12, 5))
ax[0].scatter(summ.median_open_peaks_per_cell, summ.n_up, s=20, color="#2a6fb0")
ax[0].set_xlabel("median open peaks per cell")
ax[0].set_ylabel("marker peaks (up)")
ax[1].scatter(summ.median_open_peaks_per_cell, summ.median_log2fc, s=20, color="#2a6fb0")
ax[1].set_xscale("log")
ax[1].set_xlabel("median open peaks per cell")
ax[1].set_ylabel("median log2fc of tested peaks")
ax[1].set_title(f"r = {r:.2f}", loc="left")
for a in ax:
    for c in clusters:
        a.annotate(c[:14], (summ.loc[c, "median_open_peaks_per_cell"],
                            summ.loc[c, "n_up" if a is ax[0] else "median_log2fc"]), fontsize=6, color="#444")
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(res / "plots" / "04_depth.png", dpi=150)
plt.close(fig)
print("done")
