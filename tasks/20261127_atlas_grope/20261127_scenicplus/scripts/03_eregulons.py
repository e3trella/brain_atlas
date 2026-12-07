# Summarize the SCENIC+ direct eRegulons: size, cluster specificity of their AUCell scores, and agreement between
# TF expression, target-gene AUC and target-region AUC across clusters.
# Input: Snakemake/eRegulon_direct.tsv, Snakemake/AUCell_direct.h5mu, results/gex.h5ad.
# Output: results/tables/eregulons_direct.csv, auc_{gene,region}_cluster_mean.csv, top_eregulons_per_cluster.csv;
# results/plots/01_eregulon_auc_z.png.
import anndata as ad
import matplotlib
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from src.utils import read_config, task_dir

ORDER = ["Oligodendrocyte", "Committed oligodendrocyte precursor", "Oligodendrocyte precursor", "Astrocyte",
         "Ependymal", "Choroid plexus", "Microglia", "T cell", "Vascular", "Fibroblast",
         "Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Deep-layer near-projecting",
         "Deep-layer corticothalamic and 6b", "Extratelencephalic excitatory", "Amygdala excitatory",
         "Hippocampal CA1-3", "Hippocampal dentate gyrus", "Thalamic excitatory", "Mammillary body",
         "Upper rhombic lip", "Lower rhombic lip", "MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier",
         "Medium spiny neuron", "Eccentric medium spiny neuron", "Striatal inhibitory interneurons",
         "Midbrain-derived inhibitory", "Cerebellar inhibitory"]

cfg = read_config(__file__)
lab = cfg["label_col"]
td = task_dir(__file__)
sm, res = td / "Snakemake", td / "results"
(res / "tables").mkdir(exist_ok=True)
(res / "plots").mkdir(exist_ok=True)

er = pd.read_csv(sm / "eRegulon_direct.tsv", sep="\t")
info = er.groupby("eRegulon_name").agg(TF=("TF", "first"), n_genes=("Gene", "nunique"),
                                       n_regions=("Region", "nunique"),
                                       gene_sig=("Gene_signature_name", "first"),
                                       region_sig=("Region_signature_name", "first"))
info["sign"] = info.index.str.extract(r"_([+-]/[+-])$", expand=False)
print(f"direct eRegulons: {len(info)}, TFs: {info.TF.nunique()}")
print(info.sign.value_counts().to_string())

m = md.read_h5mu(sm / "AUCell_direct.h5mu")
gb = m["Gene_based"].to_df().rename(columns=dict(zip(info.gene_sig, info.index)))
rb = m["Region_based"].to_df().rename(columns=dict(zip(info.region_sig, info.index)))

gex = ad.read_h5ad(res / "gex.h5ad")
labels = gex.obs.loc[gb.index, lab]
order = [c for c in ORDER if c in set(labels)]
assert len(order) == labels.nunique()

g_mean = gb.groupby(labels, observed=True).mean().loc[order]
r_mean = rb.groupby(labels, observed=True).mean().loc[order]
g_z = (g_mean - g_mean.mean()) / g_mean.std()
r_z = (r_mean - r_mean.mean()) / r_mean.std()

# TF expression: log1p of counts per 10,000, mean per cluster
X = sp.csr_matrix(gex[gb.index, sorted(set(info.TF))].X, dtype=np.float32)
X = sp.diags(1e4 / np.asarray(gex[gb.index].X.sum(1)).ravel()) @ X
tf = pd.DataFrame(np.log1p(X.toarray()), index=gb.index, columns=sorted(set(info.TF)))
tf_mean = tf.groupby(labels, observed=True).mean().loc[order]

info["top_cluster"] = r_z.idxmax()
info["max_z_region"] = r_z.max()
info["max_z_gene"] = g_z.max()
info["top_cluster_gene"] = g_z.idxmax()
info["r_gene_region"] = [np.corrcoef(g_mean[e], r_mean[e])[0, 1] for e in info.index]
info["r_tf_gene"] = [np.corrcoef(tf_mean[t], g_mean[e])[0, 1] for e, t in info.TF.items()]
info["r_tf_region"] = [np.corrcoef(tf_mean[t], r_mean[e])[0, 1] for e, t in info.TF.items()]
info = info.drop(columns=["gene_sig", "region_sig"]).sort_values("max_z_region", ascending=False)
info.to_csv(res / "tables" / "eregulons_direct.csv")
g_mean.to_csv(res / "tables" / "auc_gene_cluster_mean.csv")
r_mean.to_csv(res / "tables" / "auc_region_cluster_mean.csv")

print(f"gene-region AUC agree (r > 0.5): {(info.r_gene_region > 0.5).sum()} / {len(info)}")
for s in ["+/+", "-/+"]:
    d = info[info.sign == s]
    print(f"{s}: TF expr vs region AUC median r {d.r_tf_region.median():.2f}, r > 0.5 in {(d.r_tf_region > 0.5).sum()}"
          f" / {len(d)}")
print(f"top cluster agrees between gene and region AUC: {(info.top_cluster == info.top_cluster_gene).sum()}"
      f" / {len(info)}")

# top eRegulons per cluster: mean of gene and region z, activator eRegulons only
act = info.index[info.sign == "+/+"]
score = (g_z[act] + r_z[act]) / 2
top = pd.DataFrame([(c, e, round(score.loc[c, e], 2)) for c in order
                    for e in score.loc[c].nlargest(5).index], columns=["cluster", "eRegulon", "z"])
top.to_csv(res / "tables" / "top_eregulons_per_cluster.csv", index=False)
print(top.groupby("cluster", sort=False).apply(
    lambda d: ", ".join(f"{e.split('_')[0]} {z}" for e, z in zip(d.eRegulon, d.z))).to_string())

# heatmap: activator eRegulons with max region z >= 2, ordered by top cluster
keep = info[(info.sign == "+/+") & (info.max_z_region >= 2)]
keep = keep.assign(o=keep.top_cluster.map({c: i for i, c in enumerate(order)})).sort_values(["o", "max_z_region"],
                                                                                           ascending=[True, False])
fig, axes = plt.subplots(1, 2, figsize=(14, 3 + 0.11 * len(keep)), sharey=True)
for ax, z, t in zip(axes, [r_z, g_z], ["Region-based AUC (z across clusters)", "Gene-based AUC (z across clusters)"]):
    sns.heatmap(z[keep.index].T, ax=ax, cmap="RdBu_r", center=0, vmin=-3, vmax=3, xticklabels=True, yticklabels=True,
                cbar_kws={"shrink": 0.3})
    ax.set_title(t)
    ax.set_xlabel("")
    ax.tick_params(axis="y", labelsize=6)
    ax.tick_params(axis="x", labelsize=7)
fig.tight_layout()
fig.savefig(res / "plots" / "01_eregulon_auc_z.png", dpi=150)
print(f"heatmap: {len(keep)} activator eRegulons")
