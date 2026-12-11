# S-LDSC per GWAS (passing the h2 screen) x cell class.
#   main: class + all_peaks + baseline v1.2 -> one-sided P of the class coefficient tau
#   ld:   class + baselineLD v2.2           -> heritability enrichment (Prop. h2 / Prop. SNPs)
# (ldsc --h2-cts of CBIIT/ldsc fails under pandas 1.5, see TASK.md; --h2 fits the same model.)
# Output: results/enrich/{main,ld}/<id>/<name>.{log,results}, results/tables/enrichment.csv
import math
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
ld_dir = res / "annot/ld"
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


names = pd.read_csv(res / "annot/annotations.csv").set_index("name")["class"]
classes = names.drop("all_peaks")
h2 = pd.read_csv(res / "tables/h2_screen.csv")
gwas = h2.loc[h2["pass"], "id"].tolist()
log(f"{len(gwas)} GWAS pass the h2 screen: {gwas}")
ref = {"main": lambda n: f"{ld_dir}/{n}.,{ld_dir}/all_peaks.,{cfg['baseline']}",
       "ld": lambda n: f"{ld_dir}/{n}.,{cfg['baselineLD']}"}


def run(job):
    gid, n, model = job
    out = res / "enrich" / model / gid / n
    out.parent.mkdir(parents=True, exist_ok=True)
    if not os.path.exists(f"{out}.results"):
        r = subprocess.run([cfg["ldsc_python"], str(task_dir(__file__) / "scripts/ldsc_py3.py"), cfg["ldsc_dir"], "--h2",
                            str(res / f"gwas/munged/{gid}.sumstats.gz"), "--ref-ld-chr", ref[model](n),
                            "--w-ld-chr", cfg["weights"], "--overlap-annot", "--frqfile-chr", cfg["frq"],
                            "--print-coefficients", "--out", str(out)],
                           capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
        open(f"{out}.log", "w").write(r.stdout + r.stderr)   # CBIIT/ldsc leaves <out>.log empty
        if r.returncode != 0:
            log(f"{gid} {n} {model}: FAILED\n{r.stderr[-2000:]}")
            return None
    x = pd.read_csv(f"{out}.results", sep="\t").iloc[0]   # first category = the cell class
    z = x["Coefficient_z-score"]
    return {"id": gid, "class": classes[n], "name": n, "model": model, "category": x["Category"],
            "prop_snps": x["Prop._SNPs"], "prop_h2": x["Prop._h2"], "prop_h2_se": x["Prop._h2_std_error"],
            "enrichment": x["Enrichment"], "enrichment_se": x["Enrichment_std_error"], "enrichment_p": x["Enrichment_p"],
            "tau": x["Coefficient"], "tau_se": x["Coefficient_std_error"], "tau_z": z,
            "tau_p": 0.5 * math.erfc(z / math.sqrt(2))}       # one-sided P(tau > 0)


jobs = [(g, n, m) for g in gwas for n in classes.index for m in ref]
with ThreadPoolExecutor(cfg["threads"]) as ex:
    rows = [r for r in ex.map(run, jobs) if r is not None]
tab = pd.DataFrame(rows).merge(h2[["id", "disease"]], on="id")
tab.to_csv(res / "tables/enrichment.csv", index=False)
log(f"{len(tab)} / {len(jobs)} runs done")
