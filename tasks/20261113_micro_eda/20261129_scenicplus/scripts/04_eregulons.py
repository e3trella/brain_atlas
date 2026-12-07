# Summarize the SCENIC+ direct eRegulons: size, subtype specificity of their AUCell scores, agreement between
# TF expression, target-gene AUC and target-region AUC across subtypes, and correlation with ATAC depth.
# Input: Snakemake/eRegulon_direct.tsv, Snakemake/AUCell_direct.h5mu, results/gex.h5ad.
# Output: results/tables/eregulons_direct.csv, auc_{gene,region}_subtype_mean.csv, top_eregulons_per_subtype.csv;
# results/plots/01_eregulon_auc_z.png.
import anndata as ad
import matplotlib
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from src.utils import read_config, task_dir

cfg = read_config(__file__)
lab = cfg["label_col"]
td = task_dir(__file__)
sm, res = td / "Snakemake", td / "results"
(res / "tables").mkdir(exist_ok=True)
(res / "plots").mkdir(exist_ok=True)
names = {k: v[0] for k, v in yaml.safe_load(open(cfg["dotplot_config"]))["subtypes"].items()}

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
order = [c for c in names if c in set(labels)]
assert len(order) == labels.nunique()

g_mean = gb.groupby(labels).mean().loc[order]
r_mean = rb.groupby(labels).mean().loc[order]
g_z = (g_mean - g_mean.mean()) / g_mean.std()
r_z = (r_mean - r_mean.mean()) / r_mean.std()
depth = gex.obs.loc[gb.index].groupby(lab).n_open_peaks.mean().loc[order]

# TF expression: log1p of counts per 10,000, mean per subtype
tfs = sorted(set(info.TF))
X = sp.csr_matrix(gex[gb.index].X, dtype=np.float32)
X = sp.diags(1e4 / np.asarray(X.sum(1)).ravel()) @ X
tf = pd.DataFrame(np.log1p(X[:, gex.var_names.get_indexer(tfs)].toarray()), index=gb.index, columns=tfs)
tf_mean = tf.groupby(labels).mean().loc[order]

info["top_subtype"] = r_z.idxmax()
info["max_z_region"] = r_z.max()
info["top_subtype_gene"] = g_z.idxmax()
info["max_z_gene"] = g_z.max()
info["r_gene_region"] = [np.corrcoef(g_mean[e], r_mean[e])[0, 1] for e in info.index]
info["r_tf_gene"] = [np.corrcoef(tf_mean[t], g_mean[e])[0, 1] for e, t in info.TF.items()]
info["r_tf_region"] = [np.corrcoef(tf_mean[t], r_mean[e])[0, 1] for e, t in info.TF.items()]
info["r_region_depth"] = [np.corrcoef(depth, r_mean[e])[0, 1] for e in info.index]
info = info.drop(columns=["gene_sig", "region_sig"]).sort_values("max_z_region", ascending=False)
info.to_csv(res / "tables" / "eregulons_direct.csv")
g_mean.to_csv(res / "tables" / "auc_gene_subtype_mean.csv")
r_mean.to_csv(res / "tables" / "auc_region_subtype_mean.csv")

print("mean open peaks per cell per subtype:\n" + depth.round(0).to_string())
print(f"gene-region AUC agree (r > 0.5): {(info.r_gene_region > 0.5).sum()} / {len(info)}")
print(f"region AUC follows depth (r > 0.7): {(info.r_region_depth > 0.7).sum()} / {len(info)}")
for s in ["+/+", "-/+"]:
    d = info[info.sign == s]
    print(f"{s}: TF expr vs region AUC median r {d.r_tf_region.median():.2f}, r > 0.5 in {(d.r_tf_region > 0.5).sum()}"
          f" / {len(d)}")
print(f"top subtype agrees between gene and region AUC: {(info.top_subtype == info.top_subtype_gene).sum()}"
      f" / {len(info)}")

# top eRegulons per subtype: mean of gene and region z, activator eRegulons only
act = info.index[info.sign == "+/+"]
score = (g_z[act] + r_z[act]) / 2
top = pd.DataFrame([(c, e, round(score.loc[c, e], 2)) for c in order
                    for e in score.loc[c].nlargest(5).index], columns=[lab, "eRegulon", "z"])
top.to_csv(res / "tables" / "top_eregulons_per_subtype.csv", index=False)
print(top.groupby(lab, sort=False).apply(
    lambda d: ", ".join(f"{e.split('_')[0]} {z}" for e, z in zip(d.eRegulon, d.z))).to_string())

# heatmap: activator eRegulons with max region or gene z >= 2, ordered by top subtype (region-based)
keep = info[(info.sign == "+/+") & ((info.max_z_region >= 2) | (info.max_z_gene >= 2))]
keep = keep.assign(o=keep.top_subtype.map({c: i for i, c in enumerate(order)})).sort_values(
    ["o", "max_z_region"], ascending=[True, False])
fig, axes = plt.subplots(1, 2, figsize=(11, 3 + 0.12 * len(keep)), sharey=True)
for ax, z, t in zip(axes, [r_z, g_z], ["Region-based AUC (z across subtypes)", "Gene-based AUC (z across subtypes)"]):
    sns.heatmap(z[keep.index].T.rename(columns=names), ax=ax, cmap="RdBu_r", center=0, vmin=-3, vmax=3,
                xticklabels=True, yticklabels=True, cbar_kws={"shrink": 0.3})
    ax.set_title(t)
    ax.set_xlabel("")
    ax.tick_params(axis="y", labelsize=6)
    ax.tick_params(axis="x", labelsize=7)
fig.tight_layout()
fig.savefig(res / "plots" / "01_eregulon_auc_z.png", dpi=150)
print(f"heatmap: {len(keep)} activator eRegulons")
