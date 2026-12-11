# Cell-class-specific peaks from the pseudobulk open counts: top top_frac peaks per class by depth-normalised
# specificity, plus all peaks as control. Output: results/annot/bed/<name>.bed, results/tables/class_summary.csv,
# results/tables/topset_jaccard.csv, results/annot/annotations.csv (name -> class)
import re

import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
bed_dir = res / "annot/bed"
bed_dir.mkdir(parents=True, exist_ok=True)
(res / "tables").mkdir(exist_ok=True)

counts = pd.read_csv(res / "pseudobulk/open_counts.csv.gz", index_col="peak")
cells = pd.read_csv(res / "pseudobulk/class_cells.csv").set_index("class")["n_cells"]
frac = counts / cells[counts.columns].values                    # p_{c,j}
q = frac / frac.mean(axis=0)                                    # q_{c,j}: each class scaled to mean 1 over peaks
spec = q.div(q.sum(axis=1), axis=0).fillna(0)                   # s_{c,j}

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
for c in spec.columns:
    peaks = spec[c].nlargest(n_top).index
    name = safe(c)
    names[name] = c
    top[c] = set(peaks)
    write_bed(peaks, name)
    rows.append({"class": c, "name": name, "n_cells": cells[c], "mean_frac_all": frac[c].mean(),
                 "mean_frac_top": frac.loc[peaks, c].mean(), "min_spec_top": spec.loc[peaks, c].min(),
                 "bp_top": int((coord.loc[peaks, "end"] - coord.loc[peaks, "start"]).sum())})
pd.Series(names, name="class").rename_axis("name").to_csv(res / "annot/annotations.csv")
summ = pd.DataFrame(rows)
summ.to_csv(res / "tables/class_summary.csv", index=False)
print(summ.to_string(index=False))
jac = pd.DataFrame({a: {b: len(top[a] & top[b]) / len(top[a] | top[b]) for b in top} for a in top})
jac.to_csv(res / "tables/topset_jaccard.csv")
print(f"{n_top} peaks per class; all peaks {int((coord['end'] - coord['start']).sum())} bp")
