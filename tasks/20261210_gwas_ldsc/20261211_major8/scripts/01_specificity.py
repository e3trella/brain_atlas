# Merge parent classes into the 8 cell types (sum of open-cell counts and cells), then top_frac peaks per type by
# depth-normalised specificity among the 8 types, plus all peaks as control.
# Output: results/annot/bed/<name>.bed, results/annot/annotations.csv, results/tables/type_summary.csv,
# results/tables/topset_jaccard.csv
import re

import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
bed_dir = res / "annot/bed"
bed_dir.mkdir(parents=True, exist_ok=True)
(res / "tables").mkdir(exist_ok=True)

counts = pd.read_csv(f"{cfg['parent_results']}/pseudobulk/open_counts.csv.gz", index_col="peak")
cells = pd.read_csv(f"{cfg['parent_results']}/pseudobulk/class_cells.csv").set_index("class")["n_cells"]
members = [m for ms in cfg["classes"].values() for m in ms]
assert set(members) <= set(counts.columns) and len(members) == len(set(members))

counts = pd.DataFrame({t: counts[ms].sum(axis=1) for t, ms in cfg["classes"].items()})
n_cells = pd.Series({t: cells[ms].sum() for t, ms in cfg["classes"].items()})
frac = counts / n_cells                                          # p_{c,j}
q = frac / frac.mean(axis=0)                                    # q_{c,j}: each type scaled to mean 1 over peaks
spec = q.div(q.sum(axis=1), axis=0).fillna(0)                   # s_{c,j} among the 8 types

coord = counts.index.to_series().str.extract(r"^(chr[^:]+):(\d+)-(\d+)$")
coord.columns = ["chr", "start", "end"]
coord[["start", "end"]] = coord[["start", "end"]].astype(int)
assert coord.notna().all().all()


def safe(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")


def write_bed(peaks, name):
    coord.loc[peaks].sort_values(["chr", "start"]).to_csv(bed_dir / f"{name}.bed", sep="\t", header=False, index=False)


n_top = int(np.ceil(cfg["top_frac"] * len(spec)))
write_bed(counts.index, "all_peaks")
names, top, rows = {"all_peaks": "all peaks"}, {}, []
for t in spec.columns:
    peaks = spec[t].nlargest(n_top).index
    names[safe(t)] = t
    top[t] = set(peaks)
    write_bed(peaks, safe(t))
    rows.append({"type": t, "name": safe(t), "n_classes": len(cfg["classes"][t]), "n_cells": n_cells[t],
                 "mean_frac_all": frac[t].mean(), "mean_frac_top": frac.loc[peaks, t].mean(),
                 "min_spec_top": spec.loc[peaks, t].min(), "median_spec_top": spec.loc[peaks, t].median(),
                 "bp_top": int((coord.loc[peaks, "end"] - coord.loc[peaks, "start"]).sum())})
pd.Series(names, name="type").rename_axis("name").to_csv(res / "annot/annotations.csv")
summ = pd.DataFrame(rows)
summ.to_csv(res / "tables/type_summary.csv", index=False)
print(summ.to_string(index=False))
jac = pd.DataFrame({a: {b: len(top[a] & top[b]) / len(top[a] | top[b]) for b in top} for a in top})
jac.to_csv(res / "tables/topset_jaccard.csv")
print(jac.round(3).to_string())
print(f"{n_top} peaks per type")
