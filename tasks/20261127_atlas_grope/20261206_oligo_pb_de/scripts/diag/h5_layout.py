# HDF5 layout of the RNA h5ad files (printed only): X dtype / chunks / compression, and whether the cells of each sample
# are contiguous in the row order.
import h5py
import numpy as np

for p in ["data/processed/Atlas_20260721/output/rna/rna_midas_epoch2000.h5ad", "data/processed/Atlas_20260721/merged_rna.h5ad"]:
    f = h5py.File(p, "r")
    print(p, dict(f["X"].attrs))
    for k in ["data", "indices", "indptr"]:
        d = f["X"][k]
        print(" ", k, d.shape, d.dtype, d.chunks, d.compression)
    obs = f["obs"]
    print("  obs keys:", list(obs.keys())[:20])
    if "batch" in obs:
        b = obs["batch"]
        codes = b["codes"][:] if isinstance(b, h5py.Group) else b[:]
        n_runs = 1 + int(np.sum(codes[1:] != codes[:-1]))
        print("  batch runs:", n_runs, " batches:", len(np.unique(codes)))
