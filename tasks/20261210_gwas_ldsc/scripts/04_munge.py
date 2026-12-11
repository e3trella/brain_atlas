# Harmonise each GWAS in config.yaml to SNP, A1, A2, P, BETA or Z, N, FRQ on HapMap3 rsIDs, then munge_sumstats.py.
# Output: results/gwas/clean/<id>.tsv, results/gwas/munged/<id>.sumstats.gz, results/tables/munge_summary.csv
import re
import subprocess
import tarfile
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
for d in ["gwas/clean", "gwas/munged", "tables"]:
    (res / d).mkdir(parents=True, exist_ok=True)
t0 = time.time()
NA = ["NA", "#NA", "NaN", "nan", "", "."]
COMP = str.maketrans("ACGT", "TGCA")


def log(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


@lru_cache(None)
def hm3():
    return set(pd.read_csv(cfg["hm3"], header=None)[0])


@lru_cache(None)
def bim(build):
    """HapMap3 SNPs of the 1000G bim of a build, keyed by chr:pos."""
    prefix = cfg["plink_hg38"] if build == "hg38" else cfg["bim_hg19"]
    b = pd.concat([pd.read_csv(f"{prefix}{c}.bim", sep=r"\s+", header=None,
                               names=["chr", "rsid", "cm", "pos", "b1", "b2"], dtype={"chr": str})
                   for c in range(1, 23)])
    b = b[b["rsid"].isin(hm3())]
    b["key"] = b["chr"] + ":" + b["pos"].astype(str)
    return b[["key", "rsid", "b1", "b2"]].drop_duplicates("key", keep=False)


def map_by_position(df, g):
    """rsID by chr:pos and matching alleles (either strand); build auto picks the build with more matches."""
    chrom = df[g["chr"]].astype(str).str.strip().str.replace("^chr", "", regex=True)
    key = chrom + ":" + pd.to_numeric(df[g["pos"]], errors="coerce").astype("Int64").astype(str)
    builds = ["hg19", "hg38"] if g["build"] == "auto" else [g["build"]]
    best = None
    for b in builds:
        m = pd.DataFrame({"key": key, "A1": df["A1"], "A2": df["A2"]}).merge(bim(b), on="key", how="left")
        ok = (((m["A1"] == m["b1"]) & (m["A2"] == m["b2"])) | ((m["A1"] == m["b2"]) & (m["A2"] == m["b1"]))
                      | ((m["A1"].str.translate(COMP) == m["b1"]) & (m["A2"].str.translate(COMP) == m["b2"]))
                      | ((m["A1"].str.translate(COMP) == m["b2"]) & (m["A2"].str.translate(COMP) == m["b1"])))
        rsid = m["rsid"].where(ok).values
        n = int(pd.notna(rsid).sum())
        log(f"{g['id']}: {n} HapMap3 SNPs matched on {b}")
        if best is None or n > best[1]:
            best = (rsid, n, b)
    return best[0], best[2]


@lru_cache(None)
def apoe_snps():
    w = cfg["apoe_window"]
    b = pd.read_csv(f"{cfg['plink_hg38']}{w['chr']}.bim", sep=r"\s+", header=None, usecols=[1, 3], names=["rsid", "pos"])
    return set(b.loc[b["pos"].between(w["start"], w["end"]), "rsid"])


def process(g):
    s = {"id": g["id"], "disease": g["disease"], "file": g["path"]}
    ncols = g["n"] if isinstance(g.get("n"), list) else ([g["n"]] if "n" in g else [])
    cols = [g[k] for k in ["snp", "chr", "pos", "a1", "a2", "p", "effect", "frq", "info"] if k in g] + ncols
    src = tarfile.open(g["path"], "r:gz").extractfile(g["tar_member"]) if "tar_member" in g else g["path"]
    df = pd.read_csv(src, sep="\t", usecols=cols, dtype=str, na_values=NA, keep_default_na=True)
    s["n_rows"] = len(df)
    df["A1"] = df[g["a1"]].str.strip().str.upper()
    df["A2"] = df[g["a2"]].str.strip().str.upper()

    if "snp" in g:
        snp = df[g["snp"]].str.strip()
        if "snp_regex" in g:
            snp = snp.str.extract(g["snp_regex"], expand=False)
        s["build"] = "rsID in file"
    else:
        snp, s["build"] = map_by_position(df, g)
    eff = pd.to_numeric(df[g["effect"]], errors="coerce")
    if g["effect_type"] == "or":
        eff = np.log(eff.where(eff > 0))
    out = pd.DataFrame({"SNP": snp, "A1": df["A1"], "A2": df["A2"], "P": pd.to_numeric(df[g["p"]], errors="coerce"),
                        "Z" if g["effect_type"] == "z" else "BETA": eff})
    if ncols:
        out["N"] = sum(pd.to_numeric(df[c], errors="coerce") for c in ncols)
        s["n_placeholder"] = False
    else:
        out["N"] = float(cfg["n_placeholder"])
        s["n_placeholder"] = True
    if "frq" in g:
        out["FRQ"] = pd.to_numeric(df[g["frq"]], errors="coerce")
    if "info" in g:
        info = pd.to_numeric(df[g["info"]], errors="coerce")
        s["n_info_removed"] = int((info < cfg["info_min"]).sum())
        out = out[~(info < cfg["info_min"])]
    del df

    out = out[out["SNP"].isin(hm3())]
    s["n_hm3"] = len(out)
    out = out.dropna(subset=["SNP", "A1", "A2", "P", out.columns[4], "N"])
    out = out[(out["P"] > 0) & (out["P"] <= 1) & (out["N"] > 0)]
    out = out[~out["SNP"].duplicated(keep=False)]
    if g.get("exclude_apoe"):
        apoe = out["SNP"].isin(apoe_snps())
        s["n_apoe_removed"] = int(apoe.sum())
        out = out[~apoe]
    s["n_clean"] = len(out)
    s["median_N"] = float(out["N"].median())
    clean = res / "gwas/clean" / f"{g['id']}.tsv"   # uncompressed: munge_sumstats.py of CBIIT/ldsc cannot read .gz headers
    out.to_csv(clean, sep="\t", index=False)
    del out

    munged = res / "gwas/munged" / g["id"]
    r = subprocess.run([cfg["ldsc_python"], f"{cfg['ldsc_dir']}/munge_sumstats.py", "--sumstats", str(clean),
                        "--out", str(munged), "--chunksize", "500000"], capture_output=True, text=True)
    s["munge_ok"] = r.returncode == 0
    txt = open(f"{munged}.log").read() if r.returncode == 0 else r.stderr[-2000:]
    for k, pat in [("n_munged", r"Writing summary statistics for (\d+) SNPs \((\d+) with nonmissing beta\)"),
                   ("mean_chi2", r"Mean chi\^2 = ([\d.]+)"), ("lambda_gc", r"Lambda GC = ([\d.]+)"),
                   ("n_gws", r"(\d+) Genome-wide significant SNPs")]:
        m = re.search(pat, txt)
        s[k] = float(m.group(2) if k == "n_munged" else m.group(1)) if m else np.nan
    if r.returncode != 0:
        log(f"{g['id']}: munge failed\n{txt}")
    log(f"{g['id']}: {s}")
    return s


def run(g):
    """process() of one GWAS; an error is logged and reported in the table instead of stopping the others."""
    try:
        return process(g)
    except Exception:
        log(f"{g['id']}: ERROR\n{traceback.format_exc()}")
        return {"id": g["id"], "disease": g["disease"], "file": g["path"], "error": traceback.format_exc(limit=1)}


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=6) as ex:
        rows = list(ex.map(run, cfg["gwas"]))
    tab = pd.DataFrame(rows)
    tab.to_csv(res / "tables/munge_summary.csv", index=False)
    print(tab.drop(columns="file").to_string(index=False))
    log("done")
