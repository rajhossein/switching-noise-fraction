#!/usr/bin/env python3
"""
inspect_h5ad.py -- quick look at an atlas .h5ad before extraction (backed mode; loads obs only
plus a small sample of the count matrix). Answers: which obs columns exist, what values do
tissue / cell type / age / sex / mouse / method take, and where the raw integer counts are.

    python inspect_h5ad.py h5ad/tabula-muris-senis-droplet-official-raw-obj.h5ad > inspect_TMS.txt
"""
import re
import sys

import pandas as pd

import anndata as ad
import numpy as np
import scipy.sparse as sp


def sample(M, n=2000):
    """first n rows of a (possibly backed) matrix, as a dense-free value vector"""
    try:
        S = M[:n]
    except Exception as e:  # noqa: BLE001
        return f"cannot read ({e})"
    v = S.data if sp.issparse(S) else np.asarray(S).ravel()
    v = v[np.isfinite(v)]
    if v.size == 0:
        return "empty"
    integer = np.allclose(v, np.rint(v))
    return (f"dtype={v.dtype} nnz_sample={v.size} min={v.min():.3g} max={v.max():.3g} "
            f"integer={integer}  -> {'RAW COUNTS' if integer and v.min() >= 0 and v.max() > 1.5 else 'not counts'}")


path = sys.argv[1]
a = ad.read_h5ad(path, backed="r")
print(f"file: {path}\nshape (cells x genes): {a.shape}")
print("\nobs columns:", list(a.obs.columns))
print("var columns:", list(a.var.columns), "\nfirst var_names:", list(a.var_names[:8]))
print("layers:", list(a.layers.keys()), "| raw:", a.raw is not None)

print("\nX:", sample(a.X))
for k in a.layers.keys():
    print(f"layers['{k}']:", sample(a.layers[k]))
if a.raw is not None:
    print("raw.X:", sample(a.raw.X), "| raw shape", a.raw.shape)

shown = ["method", "tissue", "subtissue", "age", "sex", "mouse.id", "individual", "donor",
         "cell_ontology_class"]
# plus every other short categorical column (catches chemistry / 10x version / channel columns)
shown += [c for c in a.obs.columns if c not in shown and a.obs[c].astype(str).nunique() <= 60]
for c in shown:
    if c in a.obs:
        vc = a.obs[c].astype(str).value_counts()
        print(f"\n--- {c}: {len(vc)} values")
        print(vc.head(80).to_string())

if {"mouse.id", "age", "sex"} <= set(a.obs.columns):
    print("\n--- mice (mouse.id x age x sex, droplet cells)")
    print(a.obs.groupby(["mouse.id", "age", "sex"], observed=True).size()
          .rename("n_cells").reset_index().to_string(index=False))
    print("\n--- tissues per age")
    print(a.obs.groupby(["tissue", "age"], observed=True).size().unstack(fill_value=0).to_string())

dcol = next((c for c in ["mouse.id", "individual", "donor"] if c in a.obs), None)
if dcol and dcol != "mouse.id":
    for c in ["method", "tissue"] + [c for c in a.obs.columns if re.search(r"chem|version|kit|10x|assay", c, re.I)]:
        if c in a.obs and c != dcol and a.obs[c].astype(str).nunique() <= 200:
            print(f"\n--- {c} x {dcol} (cells)")
            print(pd.crosstab(a.obs[c].astype(str), a.obs[dcol].astype(str)).to_string())

for c in ["n_counts", "n_genes", "total_counts", "n_genes_by_counts"]:
    if c in a.obs:
        print(f"\n{c}: min={a.obs[c].min():.0f} median={a.obs[c].median():.0f} max={a.obs[c].max():.0f}")
