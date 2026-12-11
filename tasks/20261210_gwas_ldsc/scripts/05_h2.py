# Total SNP heritability of each munged GWAS (baseline v1.2), used to decide which GWAS go into the enrichment step.
# Output: results/h2/<id>.log, results/tables/h2_screen.csv
import os
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
(res / "h2").mkdir(parents=True, exist_ok=True)
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


def h2(gid):
    out = res / "h2" / gid
    r = subprocess.run([cfg["ldsc_python"], str(task_dir(__file__) / "scripts/ldsc_py3.py"), cfg["ldsc_dir"], "--h2", str(res / f"gwas/munged/{gid}.sumstats.gz"),
                        "--ref-ld-chr", cfg["baseline"], "--w-ld-chr", cfg["weights"], "--overlap-annot",
                        "--frqfile-chr", cfg["frq"], "--out", str(out)],
                       capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
    txt = r.stdout + r.stderr          # CBIIT/ldsc leaves <out>.log empty and prints the log to stdout
    open(f"{out}.log", "w").write(txt)
    s = {"id": gid, "ok": r.returncode == 0}
    pats = {"h2": r"Total Observed scale h2: (\S+) \((\S+)\)", "lambda_gc": r"Lambda GC: (\S+)",
            "mean_chi2": r"Mean Chi\^2: (\S+)", "intercept": r"Intercept: (\S+) \((\S+)\)", "ratio": r"Ratio: (\S+)"}
    for k, pat in pats.items():
        m = re.search(pat, txt)
        s[k] = float(m.group(1)) if m and m.group(1) != "NA" else np.nan
        if k in ("h2", "intercept"):
            s[k + "_se"] = float(m.group(2)) if m else np.nan
    log(f"{gid}: {s}")
    return s


summ = pd.read_csv(res / "tables/munge_summary.csv")
ids = summ.loc[summ["munge_ok"] == True, "id"].tolist()
with ThreadPoolExecutor(cfg["threads"]) as ex:
    tab = pd.DataFrame(list(ex.map(h2, ids)))
tab["h2_z"] = tab["h2"] / tab["h2_se"]
tab["pass"] = tab["h2_z"] >= cfg["h2_z_min"]
tab = summ[["id", "disease", "n_placeholder", "median_N", "n_munged", "n_gws"]].merge(tab, on="id")
tab.to_csv(res / "tables/h2_screen.csv", index=False)
print(tab.to_string(index=False))
log("done")
