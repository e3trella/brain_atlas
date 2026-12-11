# 04_inspect_h5ad.py: structure of the measured snRNA h5ad (no matrix is loaded), and how its cells match the
# C3 cells of the corrected metadata.
import sys
import h5py
import numpy as np
import pandas as pd

H5 = "data/processed/Atlas_20260721/merged_rna.h5ad"


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a])


def col(g, name):
    """Read one obs/var column (plain array or categorical)."""
    c = g[name]
    if isinstance(c, h5py.Group):  # categorical
        return dec(c["categories"][:])[c["codes"][:]]
    return dec(c[:]) if c.dtype.kind in "OS" else c[:]


f = h5py.File(H5, "r")
print("top-level:", list(f.keys()))
for k in f.keys():
    o = f[k]
    if isinstance(o, h5py.Group):
        print(f"  {k}: group, attrs={dict(o.attrs)}, keys={list(o.keys())[:30]}")
    else:
        print(f"  {k}: dataset {o.shape} {o.dtype}")

X = f["X"]
print("X:", dict(X.attrs))
if isinstance(X, h5py.Group):
    d = X["data"][:1_000_000]
    print("  first 1e6 stored values: all integer", bool(np.all(d == np.round(d))), "min", d.min(), "max", d.max(),
          "dtype", d.dtype)
for k in f.get("layers", {}).keys():
    L = f["layers"][k]
    print("layer", k, dict(L.attrs))
    if isinstance(L, h5py.Group):
        d = L["data"][:1_000_000]
        print("  first 1e6 stored values: all integer", bool(np.all(d == np.round(d))), "min", d.min(), "max", d.max())
if "raw" in f:
    print("raw keys:", list(f["raw"].keys()))

obs, var = f["obs"], f["var"]
oi, vi = obs.attrs["_index"], var.attrs["_index"]
obs_names = col(obs, oi)
var_names = col(var, vi)
print("n_obs", len(obs_names), "n_var", len(var_names))
print("obs columns:", list(obs.attrs.get("column-order", [])))
print("var columns:", list(var.attrs.get("column-order", [])))
print("first obs names:", list(obs_names[:5]))
print("first var names:", list(var_names[:5]))
print("obs names unique:", len(set(obs_names)) == len(obs_names))
for c in obs.attrs.get("column-order", []):
    v = col(obs, c)
    nu = len(pd.unique(v))
    if nu <= 40:
        print(f"obs[{c}] {nu} values:", dict(pd.Series(v).value_counts().head(40)))
    else:
        print(f"obs[{c}] {nu} distinct, e.g.", list(v[:3]))
sys.stdout.flush()
