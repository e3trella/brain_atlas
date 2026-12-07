# Summarize the pySCENIC regulons and their AUCell scores in all kept cells. Run with the SCENIC+ environment python
# (has pySCENIC, matplotlib and seaborn). --test reads results_test/.
# Output (results/tables/): regulons.csv (size, top targets), regulon_targets.csv.gz (TF, target, weight),
#   auc_subtype_mean.csv, auc_subtype_z.csv (z of subtype means across subtypes), rss_subtype.csv,
#   top_regulons_per_subtype.csv, auc_subtype_modality_mean.csv, regulon_depth_cor.csv (Spearman r with nFeature_RNA)
# Plots (results/plots/): 01_regulon_auc_z.png, 02_regulon_rss.png
import sys

import matplotlib
import numpy as np
import pandas as pd
import yaml
from pyscenic.cli.utils import load_signatures
from pyscenic.rss import regulon_specificity_scores

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from src.utils import read_config, task_dir

cfg = read_config(__file__)
lab = cfg["label_col"]
td = task_dir(__file__)
res = td / ("results_test" if "--test" in sys.argv else "results")
(res / "tables").mkdir(exist_ok=True)
(res / "plots").mkdir(exist_ok=True)
names = {k: v[0] for k, v in yaml.safe_load(open(cfg["dotplot_config"]))["subtypes"].items()}

# ---------- regulons ----------
regs = load_signatures(str(res / "regulons.csv"))
long = pd.DataFrame([(r.name, r.transcription_factor, g, w) for r in regs for g, w in r.gene2weight.items()],
                    columns=["regulon", "TF", "target", "weight"]).sort_values(["regulon", "weight"],
                                                                                ascending=[True, False])
long.to_csv(res / "tables" / "regulon_targets.csv.gz", index=False)
info = long.groupby("regulon").agg(TF=("TF", "first"), n_targets=("target", "size"),
                                   top_targets=("target", lambda x: ",".join(x[:20])))
print(f"regulons: {len(info)}, TFs: {info.TF.nunique()}; targets per regulon median {info.n_targets.median():.0f}"
      f" (range {info.n_targets.min()}-{info.n_targets.max()})")

# ---------- AUC ----------
obs = pd.read_csv(td / "results" / "export" / "cells.csv", index_col="cell")
auc = pd.read_csv(res / "auc_mtx.csv", index_col=0)
obs = obs.loc[auc.index]
order = [s for s in names if s in set(obs[lab])]

mean = auc.groupby(obs[lab]).mean().loc[order]
z = (mean - mean.mean()) / mean.std()
rss = regulon_specificity_scores(auc, obs[lab]).loc[order]
depth = auc.corrwith(obs.nFeature_RNA, method="spearman")
info["frac_cells_auc_gt0"] = (auc > 0).mean()
info["top_subtype_mean"] = mean.idxmax()
info["max_z"] = z.max()
info["r_nFeature_RNA"] = depth
info.to_csv(res / "tables" / "regulons.csv")
mean.to_csv(res / "tables" / "auc_subtype_mean.csv")
z.to_csv(res / "tables" / "auc_subtype_z.csv")
rss.to_csv(res / "tables" / "rss_subtype.csv")
depth.rename("spearman_r").to_csv(res / "tables" / "regulon_depth_cor.csv")
auc.groupby([obs[lab], obs.DATA_MODALITY]).mean().to_csv(res / "tables" / "auc_subtype_modality_mean.csv")

top = []
for s in order:
    t = rss.loc[s].nlargest(cfg["n_top_plot"])
    top.append(pd.DataFrame({"subtype": s, "regulon": t.index, "rss": t.values, "z": z.loc[s, t.index].values,
                             "n_targets": info.loc[t.index, "n_targets"].values,
                             "r_nFeature_RNA": depth[t.index].values}))
top = pd.concat(top)
top.to_csv(res / "tables" / "top_regulons_per_subtype.csv", index=False)
print(top.groupby("subtype", sort=False).regulon.apply(", ".join).to_string())

# ---------- plots ----------
sel = list(dict.fromkeys(top.regulon))
lbl = [f"{names[s]}{' *' if s in cfg['grn_subtypes'] else ''}" for s in order]
for fn, d, kw in [("01_regulon_auc_z.png", z, dict(cmap="RdBu_r", center=0, vmin=-3, vmax=3)),
                  ("02_regulon_rss.png", rss, dict(cmap="viridis"))]:
    fig, ax = plt.subplots(figsize=(0.22 * len(sel) + 3, 5))
    sns.heatmap(d[sel].set_axis(lbl), ax=ax, xticklabels=True, yticklabels=True, **kw)
    ax.set_xlabel(f"top {cfg['n_top_plot']} regulons per subtype by RSS (* = subtype used for GRN)")
    ax.tick_params(axis="x", labelsize=7)
    fig.tight_layout()
    fig.savefig(res / "plots" / fn, dpi=150)
    plt.close(fig)
