# pySCENIC (RNA only, not SCENIC+) on the counts exported by 01_export.R. Run with the pySCENIC environment python.
# 1. Looms with the same gene set (noise genes removed, detected in >= min_frac_cells of the GRN cells):
#    grn.loom (GRN cells of grn_subtypes) and all.loom (all kept cells, 12 subtypes)
# 2. grn: GRNBoost2 on grn.loom -> adj.tsv
# 3. ctx: cisTarget pruning with both gene-based v10 rankings, --mask_dropouts -> regulons.csv
# 4. aucell: regulon AUC of all kept cells -> auc_mtx.csv
# A step is skipped if its output exists. --test: 100 GRN cells per subtype, 2,000 cells for AUCell, in results_test/.
import subprocess
import sys
from pathlib import Path

import h5py
import loompy
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.utils import read_config, task_dir

cfg = read_config(__file__)
test = "--test" in sys.argv
td = task_dir(__file__)
exp = td / "results" / "export"
out = td / ("results_test" if test else "results")
out.mkdir(exist_ok=True)
bindir = Path(cfg["pyscenic_bin"])
nw, seed = str(cfg["threads"]), str(cfg["seed"])


def run(cmd, target):
    if target.exists():
        print("exists, skipped:", target, flush=True)
        return
    cmd = [str(c) for c in cmd]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


# ---------- looms ----------
obs = pd.read_csv(exp / "cells.csv")
with h5py.File(exp / "rna_counts.h5") as f:
    shape = tuple(int(v) for v in f["shape"][:])
    X = sp.csc_matrix((f["x"][:].astype(np.float32), f["i"][:], f["p"][:]), shape=shape)   # genes x cells
    genes, cells = f["rownames"].asstr()[:], f["colnames"].asstr()[:]
assert (cells == obs.cell.values).all()

grn_idx = np.flatnonzero(obs.grn.values)
all_idx = np.arange(len(obs))
if test:
    rng = np.random.default_rng(cfg["seed"])
    g = obs.iloc[grn_idx]
    grn_idx = np.sort(g.groupby(cfg["label_col"]).sample(100, random_state=cfg["seed"]).index.values)
    all_idx = np.sort(rng.choice(all_idx, 2000, replace=False))

Xg = X[:, grn_idx]
frac = np.asarray((Xg > 0).mean(axis=1)).ravel()
keep = (frac >= cfg["min_frac_cells"]) & ~np.isin(genes, cfg["noise_genes"])
tfs = set(open(cfg["tfs"]).read().split())
print(f"genes: {len(genes)} -> {keep.sum()} kept; TFs in kept genes: {len(tfs & set(genes[keep]))}")
print(f"GRN cells: {len(grn_idx)}, AUCell cells: {len(all_idx)}", flush=True)


def write_loom(path, idx):
    if not path.exists():
        loompy.create(str(path), X[keep][:, idx].tocoo(), {"Gene": genes[keep]}, {"CellID": cells[idx]})


write_loom(out / "grn.loom", grn_idx)
write_loom(out / "all.loom", all_idx)

# ---------- pySCENIC ----------
run([bindir / "python", bindir / "arboreto_with_multiprocessing.py", out / "grn.loom", cfg["tfs"],
     "--method", "grnboost2", "--output", out / "adj.tsv", "--num_workers", nw, "--seed", seed], out / "adj.tsv")
run([bindir / "pyscenic", "ctx", out / "adj.tsv", *cfg["rankings"],
     "--annotations_fname", cfg["motif_annotations"], "--expression_mtx_fname", out / "grn.loom",
     "--mode", "custom_multiprocessing", "--mask_dropouts", "--output", out / "regulons.csv",
     "--num_workers", nw], out / "regulons.csv")
run([bindir / "pyscenic", "aucell", out / "all.loom", out / "regulons.csv", "--output", out / "auc_mtx.csv",
     "--num_workers", nw, "--seed", seed], out / "auc_mtx.csv")
