# Class-level comparison of predicted (pred), reconstructed (recon) and measured (meas) ATAC, with an RNA baseline.
# Output: results/tables/classes.csv, r_pred_meas.csv, r_recon_meas.csv, class_summary.csv, per_dataset.csv
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
pb = res / "pseudobulk"
out = res / "tables"
out.mkdir(parents=True, exist_ok=True)
lab = cfg["label_col"]

grp = pd.read_csv(pb / "groups.csv")
peaks = pd.read_csv(pb / "peaks.csv")["peak"].to_numpy()
genes = pd.read_csv(pb / "genes.csv")["gene"].to_numpy()
M = {k: np.load(pb / f"{k}.npz")["x"].astype(np.float64)
     for k in ["midas_atac_noatac", "midas_atac_hasatac", "measured_atac", "rna_measured"]}
snrna = (grp["DATA_MODALITY"] == "snRNA").to_numpy()


def by_class(mat, ncol, rows):
    """Sum the groups in `rows` per class -> DataFrame classes x features, and cells per class."""
    g = grp[rows]
    x = pd.DataFrame(mat[rows], index=g[lab]).groupby(level=0).sum()
    n = g.groupby(lab)[ncol].sum()
    return x, n


src = {
    "pred": by_class(M["midas_atac_noatac"], "n_midas_atac_noatac", snrna),
    "recon": by_class(M["midas_atac_hasatac"], "n_midas_atac_hasatac", ~snrna),
    "meas": by_class(M["measured_atac"], "n_measured_atac", ~snrna),
}
rna, n_rna = by_class(M["rna_measured"], "n_rna_measured", snrna)

cls = pd.DataFrame({k: v[1] for k, v in src.items()}).fillna(0).astype(int)
cls["kept"] = (cls >= cfg["min_cells"]).all(axis=1)
cls.to_csv(out / "classes.csv", index_label="class")
kept = cls.index[cls["kept"]].tolist()
print(cls.sort_values("meas", ascending=False).to_string())
print(f"{len(kept)} classes kept")

frac = {k: (x.loc[kept].to_numpy() / n.loc[kept].to_numpy()[:, None]) for k, (x, n) in src.items()}
# peaks open in >= min_frac of the cells of at least one kept class in both pred and meas
pk = (frac["pred"].max(0) >= cfg["min_frac"]) & (frac["meas"].max(0) >= cfg["min_frac"])
print(f"{pk.sum()} of {len(peaks)} peaks pass min_frac")
frac = {k: v[:, pk] for k, v in frac.items()}


def scaled(p):
    return p / p.mean(axis=1, keepdims=True)  # divide by the class mean over peaks (depth)


def centred(p):
    L = np.log2(scaled(p) + cfg["pseudo"])
    return L - L.mean(axis=0, keepdims=True), L


def specificity(p):
    q = scaled(p)
    return q / q.sum(axis=0, keepdims=True)


def corr_rows(A, B):
    A = (A - A.mean(1, keepdims=True)) / A.std(1, keepdims=True)
    B = (B - B.mean(1, keepdims=True)) / B.std(1, keepdims=True)
    return A @ B.T / A.shape[1]


def auroc(score, pos):
    r = rankdata(score)
    n1, n0 = pos.sum(), (~pos).sum()
    return (r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


C = {k: centred(v)[0] for k, v in frac.items()}
R = {}
for k in ["pred", "recon"]:
    R[k] = pd.DataFrame(corr_rows(C[k], C["meas"]), index=kept, columns=kept)
    R[k].to_csv(out / f"r_{k}_meas.csv", index_label=f"{k}_class")

# RNA baseline mapped to peaks through the closest gene
ann = pd.read_csv(cfg["peak_annot"])
ann["peak"] = ann["peak"].str.replace("-", ":", n=1)
gene_of_peak = ann.set_index("peak").reindex(peaks[pk])["closest_gene"]
gidx = pd.Index(genes).get_indexer(gene_of_peak.fillna(""))
has_gene = gidx >= 0
cpm = rna.loc[kept].to_numpy()
cpm = cpm / cpm.sum(1, keepdims=True) * 1e6 + 1.0
cpm_peak = cpm[:, gidx[has_gene]]
print(f"{has_gene.sum()} peaks have their closest gene in the RNA gene set")

S = {k: specificity(v) for k, v in frac.items()}
s_rna = cpm_peak / cpm_peak.sum(0, keepdims=True)
C_rna = np.log2(cpm_peak)
C_rna = C_rna - C_rna.mean(0, keepdims=True)

rows = []
for i, c in enumerate(kept):
    marker = S["meas"][i] >= np.quantile(S["meas"][i], 1 - cfg["marker_frac"])
    mg = marker[has_gene]
    # partial r of pred vs meas given the RNA baseline, over peaks with a gene
    y, x, z = C["meas"][i, has_gene], C["pred"][i, has_gene], C_rna[i]
    Z = np.column_stack([np.ones_like(z), z])
    ry = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    rx = x - Z @ np.linalg.lstsq(Z, x, rcond=None)[0]
    row = {"class": c, "n_marker_peaks": int(marker.sum())}
    for k in ["pred", "recon"]:
        r = R[k].loc[c]
        row[f"r_same_{k}"] = r[c]
        row[f"r_best_other_{k}"] = r.drop(c).max()
        row[f"best_other_{k}"] = r.drop(c).idxmax()
        row[f"matched_{k}"] = r.idxmax() == c
        row[f"auroc_{k}"] = auroc(S[k][i], marker)
    row["auroc_pred_genepeaks"] = auroc(S["pred"][i, has_gene], mg)
    row["auroc_rna_genepeaks"] = auroc(s_rna[i], mg)
    row["r_rna_meas"] = np.corrcoef(C_rna[i], y)[0, 1]
    row["r_pred_meas_genepeaks"] = np.corrcoef(x, y)[0, 1]
    row["partial_r_pred_meas_given_rna"] = np.corrcoef(rx, ry)[0, 1]
    rows.append(row)
summ = pd.DataFrame(rows)
summ.to_csv(out / "class_summary.csv", index=False)
pd.set_option("display.width", 250)
print(summ.round(3).to_string(index=False))

# Per dataset. The class profiles of one dataset are centred over that dataset's own classes, and so is the measured
# reference (pooled measured ATAC restricted to the same classes), so dataset-wide shifts cancel.
# - pred: MIDAS ATAC of each snRNA-only dataset vs pooled measured ATAC
# - meas_loo: measured ATAC of each ATAC dataset vs pooled measured ATAC of the other ATAC datasets (ceiling: agreement
#   between two independent measurements)
meas_x, meas_n = M["measured_atac"][:, pk], grp["n_measured_atac"].to_numpy()


def within_dataset(P, classes, ref_x, ref_n):
    """P: classes x peaks open fractions of one dataset; ref_x / ref_n: reference counts / cells per class."""
    R = ref_x / ref_n[:, None]
    Lp, Lr = (np.log2(scaled(x) + cfg["pseudo"]) for x in (P, R))
    r = pd.DataFrame(corr_rows(Lp - Lp.mean(0), Lr - Lr.mean(0)), index=classes, columns=classes)
    return [{"class": c, "r_same": r.loc[c, c], "r_best_other": r.loc[c].drop(c).max(),
             "best_other": r.loc[c].drop(c).idxmax(), "matched": r.loc[c].idxmax() == c} for c in classes]


rows = []
for kind, sel, mat, ncol in [("pred", snrna, M["midas_atac_noatac"][:, pk], "n_midas_atac_noatac"),
                             ("meas_loo", ~snrna, meas_x, "n_measured_atac")]:
    for d, g in grp[sel & grp[lab].isin(kept)].groupby("DATASET"):
        g = g[g[ncol] >= cfg["min_cells_dataset"]]
        # reference: pooled measured ATAC of the classes, minus this dataset for meas_loo
        other = grp[~snrna & (grp["DATASET"] != d)] if kind == "meas_loo" else grp[~snrna]
        ref = other.groupby(lab).apply(lambda h: pd.Series({"rows": h["group"].tolist(), "n": h["n_measured_atac"].sum()}))
        g = g[g[lab].map(ref["n"]).fillna(0) >= cfg["min_cells"]]
        if len(g) < 3:
            continue
        classes = g[lab].tolist()
        P = mat[g["group"]] / g[ncol].to_numpy()[:, None]
        ref_x = np.stack([meas_x[ref.loc[c, "rows"]].sum(0) for c in classes])
        res_d = within_dataset(P, classes, ref_x, ref.loc[classes, "n"].to_numpy().astype(float))
        n_cells = dict(zip(classes, g[ncol]))
        rows += [{"kind": kind, "DATASET": d, "n_classes": len(classes), "n_cells": n_cells[x["class"]], **x} for x in res_d]
pdat = pd.DataFrame(rows)
pdat.to_csv(out / "per_dataset.csv", index=False)
print("\nper dataset, own class best:")
print(pdat.groupby(["kind", "DATASET"]).agg(matched=("matched", "sum"), classes=("matched", "size"),
                                            median_r_same=("r_same", "median")).round(3).to_string())
print(pdat.groupby("kind")[["matched", "r_same"]].agg(["mean", "median"]).round(3).to_string())
print(pdat.loc[~pdat["matched"]].round(3).to_string(index=False))
