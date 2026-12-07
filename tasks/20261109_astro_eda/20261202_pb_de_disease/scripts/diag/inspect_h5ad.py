# Structure of the measured RNA h5ad, read with h5py (no matrix is loaded); printed only
import h5py
import numpy as np

f = h5py.File("data/processed/Atlas_20260721/merged_rna.h5ad", "r")
print("top-level keys:", list(f.keys()))
print("attrs:", dict(f.attrs))


def describe(name, obj):
    if isinstance(obj, h5py.Dataset):
        print(f"  {name}: dataset shape={obj.shape} dtype={obj.dtype}")
    else:
        enc = obj.attrs.get("encoding-type", "")
        print(f"  {name}/: group {enc} {dict((k, v) for k, v in obj.attrs.items() if k in ('shape', 'h5sparse_shape'))}")


for k in ["X", "layers", "raw", "obsm", "uns"]:
    if k in f:
        print(f"== {k}")
        if isinstance(f[k], h5py.Dataset):
            describe(k, f[k])
        else:
            describe(k, f[k])
            for kk in f[k]:
                describe(f"{k}/{kk}", f[k][kk])
                if isinstance(f[k][kk], h5py.Group) and k in ("layers", "raw"):
                    for k3 in f[k][kk]:
                        describe(f"{k}/{kk}/{k3}", f[k][kk][k3])


def col(g, name):
    c = g[name]
    if isinstance(c, h5py.Group) and "categories" in c:
        cats = c["categories"][:].astype(str)
        return cats[c["codes"][:]]
    return c[:].astype(str) if c.dtype.kind in "SO" else c[:]


for side in ["obs", "var"]:
    g = f[side]
    idx = g.attrs["_index"]
    names = g[idx][:].astype(str)
    print(f"== {side}: n={len(names)} index='{idx}' head={list(names[:3])}")
    for c in g.keys():
        if c == idx:
            continue
        v = col(g, c)
        if v.dtype.kind in "U":
            u = np.unique(v)
            print(f"  {c}: {len(u)} unique; e.g. {list(u[:6])}")
        else:
            print(f"  {c}: numeric {v.dtype} min={np.nanmin(v)} max={np.nanmax(v)}")

# first values of X to judge raw counts vs normalised
X = f["X"]
if isinstance(X, h5py.Group):
    d = X["data"][:200000]
    print("X data sample: min", d.min(), "max", d.max(), "integer-valued", bool(np.all(d == np.round(d))))
else:
    print("X dense block:", X[:5, :5])
