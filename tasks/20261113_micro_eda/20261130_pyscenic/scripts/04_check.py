# Check of the 03_summary.py tables (prints only): regulon sizes, correlation of AUC with detected genes,
# top regulons per subtype, and z of subtype-mean AUC for the lineage / state TFs in check_tfs.
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
pd.set_option("display.width", 220)
d = task_dir(__file__) / "results" / "tables"
info = pd.read_csv(d / "regulons.csv", index_col=0)
z = pd.read_csv(d / "auc_subtype_z.csv", index_col=0)
z.index = z.index.str.split("_").str[0]

print(info.n_targets.describe().round(0).to_string())
r = info.r_nFeature_RNA
print(f"Spearman r(AUC, nFeature_RNA): median {r.median():.2f}; > 0.5: {(r > 0.5).sum()}, > 0.3: {(r > 0.3).sum()},"
      f" < -0.3: {(r < -0.3).sum()} of {len(r)}")
print("\nsubtype with the highest mean AUC:\n" + info.top_subtype_mean.value_counts().to_string())
print("\n" + pd.read_csv(d / "top_regulons_per_subtype.csv").round(3).to_string())
print("\nz of subtype-mean AUC:")
tf = [f"{g}(+)" for g in cfg["check_tfs"] if f"{g}(+)" in z]
print("absent:", [g for g in cfg["check_tfs"] if f"{g}(+)" not in z])
print(pd.concat([z[tf].T.round(1), info.loc[tf, ["n_targets", "r_nFeature_RNA"]].round(2)], axis=1).to_string())
