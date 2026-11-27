# Accessibility of the OPC / COP / Oligodendrocyte marker peaks across the three lineage clusters.
# Inputs: results/sub_atac.h5ad, results/tables/da_marker_peaks.csv.gz (from 01, 02)
import anndata as ad
import matplotlib
import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

matplotlib.use("Agg")
import matplotlib.pyplot as plt

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
lab = cfg["label_col"]
LIN = ["Oligodendrocyte precursor", "Committed oligodendrocyte precursor", "Oligodendrocyte"]
SHORT = dict(zip(LIN, ["OPC", "COP", "Oligo"]))

atac = ad.read_h5ad(res / "sub_atac.h5ad")
atac.var_names = atac.var_names.str.replace(":", "-")
up = pd.read_csv(res / "tables" / "da_marker_peaks.csv.gz")
up = up[up.cluster.isin(LIN)]

# fraction of cells with the peak open, in each lineage cluster and the maximum over all other clusters
peaks = up.peak.unique()
X = atac[:, peaks].X
pct = {}
for c in atac.obs[lab].cat.categories:
    m = (atac.obs[lab] == c).values
    pct[c] = np.asarray(X[m].mean(0)).ravel()
pct = pd.DataFrame(pct, index=peaks)
tab = pct[LIN].rename(columns=SHORT)
tab["other_max"] = pct.drop(columns=LIN).max(1)
tab["marker_of"] = up.groupby("peak").cluster.apply(lambda s: "+".join(sorted(SHORT[x] for x in s))).reindex(peaks)
g = up.drop_duplicates("peak").set_index("peak")
tab["closest_gene"] = g.closest_gene.reindex(peaks)
tab["distance"] = g.distance.reindex(peaks)

# pattern along OPC -> COP -> Oligo
o, c, l = tab.OPC, tab.COP, tab.Oligo
tab["pattern"] = np.select(
    [(o > c) & (c > l), (o < c) & (c < l), (c > o) & (c > l), (c < o) & (c < l)],
    ["decreasing", "increasing", "COP peak", "COP dip"], "tie")
tab.to_csv(res / "tables" / "oligo_lineage_peaks.csv.gz")

pd.set_option("display.width", 200)
print("marker peaks per cluster:", up.cluster.map(SHORT).value_counts().to_dict())
print("overlap of marker peak sets:\n", tab.marker_of.value_counts().to_string())
print("\npattern by marker set:\n", pd.crosstab(tab.marker_of, tab.pattern).to_string())
print("\nmedian pct by marker set:\n", tab.groupby("marker_of")[["OPC", "COP", "Oligo", "other_max"]].median().round(3).to_string())
for cl in LIN:
    t = up[up.cluster == cl].head(15).peak
    print(f"\ntop 15 marker peaks of {SHORT[cl]}:\n",
          tab.loc[t, ["OPC", "COP", "Oligo", "other_max", "marker_of", "closest_gene", "distance"]].round(3).to_string())

# COP cells: depth relative to OPC / Oligo
d = pd.Series(np.diff(atac.X.indptr), index=atac.obs_names).groupby(atac.obs[lab], observed=True).median()
print("\nmedian open peaks per cell:", d[LIN].to_dict())

# heatmap: top 30 marker peaks per lineage cluster, pct in the three clusters, ordered by cluster
rows = pd.concat([up[up.cluster == cl].head(30).assign(set=SHORT[cl]) for cl in LIN]).drop_duplicates("peak")
h = tab.loc[rows.peak, ["OPC", "COP", "Oligo", "other_max"]]
fig, ax = plt.subplots(figsize=(5, 13))
im = ax.imshow(h.values, cmap="Blues", vmin=0, vmax=h.values.max(), aspect="auto")
ax.set_xticks(range(4), ["OPC", "COP", "Oligo", "max other"])
ax.set_yticks(range(len(h)), [f"{gn} ({s})" for gn, s in zip(rows.closest_gene, rows.set)], fontsize=6)
for s in ax.spines.values():
    s.set_visible(False)
fig.colorbar(im, ax=ax, shrink=0.4, label="fraction of cells with peak open")
ax.set_title("Top 30 marker peaks of OPC, COP, Oligo", loc="left", fontsize=10)
fig.tight_layout()
fig.savefig(res / "plots" / "05_oligo_lineage_peaks.png", dpi=150)
print("done")
