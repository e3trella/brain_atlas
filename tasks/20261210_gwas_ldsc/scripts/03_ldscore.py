# Binary annotations (SNP inside a peak) on the hg38 1000G bim and their LD scores. All annotations are computed in one
# ldsc --l2 run per chromosome, then split into one file set per annotation, as ldsc --h2 needs one prefix per model term.
# Output: results/annot/ld/<name>.<chr>.{annot.gz,l2.ldscore.gz,l2.M,l2.M_5_50}
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from src.utils import read_config, task_dir

cfg = read_config(__file__)
res = task_dir(__file__) / "results"
joint_dir, ld_dir = res / "annot/joint", res / "annot/ld"
joint_dir.mkdir(parents=True, exist_ok=True)
ld_dir.mkdir(parents=True, exist_ok=True)
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)


names = pd.read_csv(res / "annot/annotations.csv")["name"].tolist()   # all_peaks first


def read_bed(name):
    """Merged intervals per chromosome as (starts, ends), 1-based inclusive."""
    b = pd.read_csv(res / f"annot/bed/{name}.bed", sep="\t", header=None, names=["chr", "start", "end"])
    out = {}
    for ch, d in b.groupby("chr"):
        s, e = d["start"].values + 1, d["end"].values
        o = np.argsort(s)
        s, e = s[o], np.maximum.accumulate(e[o])
        new = np.r_[True, s[1:] > e[:-1]]          # interval starts a new merged block
        out[ch] = (s[new], np.maximum.reduceat(e, np.flatnonzero(new)))
    return out


beds = {n: read_bed(n) for n in names}


def in_bed(pos, iv):
    if iv is None:
        return np.zeros(len(pos), np.int8)
    s, e = iv
    i = np.searchsorted(s, pos, side="right") - 1
    return ((i >= 0) & (pos <= e[np.maximum(i, 0)])).astype(np.int8)


def chrom(c):
    bim = pd.read_csv(f"{cfg['plink_hg38']}{c}.bim", sep=r"\s+", header=None, usecols=[1, 3], names=["snp", "pos"])
    A = pd.DataFrame({n: in_bed(bim["pos"].values, beds[n].get(f"chr{c}")) for n in names})
    joint = joint_dir / f"joint.{c}"
    A.to_csv(f"{joint}.annot.gz", sep="\t", index=False)
    if not os.path.exists(f"{joint}.l2.M_5_50"):
        r = subprocess.run([cfg["ldsc_python"], f"{cfg['ldsc_dir']}/ldsc.py", "--l2", "--bfile", f"{cfg['plink_hg38']}{c}",
                            "--ld-wind-cm", str(cfg["ld_wind_cm"]), "--annot", f"{joint}.annot.gz", "--thin-annot",
                            "--print-snps", cfg["hm3"], "--out", str(joint)],
                           capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "1"})
        if r.returncode != 0:
            raise RuntimeError(f"chr{c}: ldsc --l2 failed\n{r.stderr[-3000:]}")
    ld = pd.read_csv(f"{joint}.l2.ldscore.gz", sep="\t")
    M = open(f"{joint}.l2.M").read().split()
    M550 = open(f"{joint}.l2.M_5_50").read().split()
    assert ld.shape[1] == 3 + len(names) and len(M) == len(M550) == len(names)
    for i, n in enumerate(names):
        p = ld_dir / f"{n}.{c}"
        ld.iloc[:, [0, 1, 2, 3 + i]].to_csv(f"{p}.l2.ldscore.gz", sep="\t", index=False)
        open(f"{p}.l2.M", "w").write(M[i] + "\n")
        open(f"{p}.l2.M_5_50", "w").write(M550[i] + "\n")
        A[[n]].to_csv(f"{p}.annot.gz", sep="\t", index=False)
    log(f"chr{c}: {len(bim)} SNPs, {len(ld)} with LD scores, SNPs in all_peaks {A['all_peaks'].sum()}")
    return A.sum().rename(c)


with ThreadPoolExecutor(cfg["threads"]) as ex:
    n_snp = pd.concat(list(ex.map(chrom, range(1, 23))), axis=1).sum(axis=1)
print(n_snp.rename("n_snps_in_annotation").to_string())
log("done")
