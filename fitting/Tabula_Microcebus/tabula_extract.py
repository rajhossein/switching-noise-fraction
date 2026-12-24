#!/usr/bin/env python3
"""
tabula_extract.py -- inventory and extract per-(tissue, cell type[, donor]) RAW UMI
count matrices from Tabula Sapiens (or any atlas .h5ad), in the layout read by
mle_telegraph_batch.jl:

    <outdir>/<GROUP>/<GROUP>_umi_counts.mtx   GENES x CELLS, integer UMI counts
    <outdir>/<GROUP>/<GROUP>_genes.csv        column 'gene'
    <outdir>/<GROUP>/<GROUP>_cells.csv        column 'cell' + metadata
    <outdir>/manifest.csv                     one row per group (written in all modes)

Same processing as the Tabula Muris Senis ageing extractor:
  * raw counts only (never log-normalised X, never decontX-corrected counts)
  * droplet (10x) cells only; Smart-seq2 is excluded
  * cells without a cell-type label are dropped
  * genes with zero counts across the whole tissue are dropped (size factors then
    use essentially the whole transcriptome); the mean >= 2 gene filter is
    applied later, in the Julia fit

Column names are detected automatically for the two published formats:
  figshare v1 (TabulaSapiens.h5ad / TS_<Organ>.h5ad):
      counts layers['raw_counts'];  obs organ_tissue, cell_ontology_class, donor, method
  CELLxGENE Discover:
      counts raw.X;                 obs tissue, cell_type, donor_id, assay
Override with --tissue-col / --celltype-col / --donor-col / --method-col if needed.

Usage
  # 1. inventory only: which groups have >= 1000 droplet cells?  (fast, writes manifest.csv)
  python tabula_extract.py --h5ad Tabula_Sapiens_metadata.csv --dry-run   # 67 MB, no h5ad needed
  python tabula_extract.py --h5ad TabulaSapiens.h5ad --dry-run
  python tabula_extract.py --h5ad TS_*.h5ad --dry-run              # per-organ files also fine

  # 2. write matrices for the groups you choose
  python tabula_extract.py --h5ad TabulaSapiens.h5ad --select selected_groups.csv
"""
import argparse
import os
import re
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmwrite

CANDIDATES = {
    "tissue":   ["organ_tissue", "tissue", "tissue_in_publication", "organ"],
    "celltype": ["cell_ontology_class", "cell_type", "cell_ontology_class_v1"],
    "donor":    ["donor", "donor_id", "mouse.id", "individual"],
    "method":   ["method", "assay"],
}
DROPLET = re.compile(r"10x|10X|droplet|chromium", re.I)


def sanitize(s):
    s = re.sub(r"[^0-9A-Za-z]+", "_", str(s)).strip("_")
    return s or "NA"


def pick(obs, key, override):
    if override:
        if override not in obs.columns:
            sys.exit(f"--{key}-col '{override}' not in obs: {list(obs.columns)}")
        return override
    for c in CANDIDATES[key]:
        if c in obs.columns:
            return c
    return None


def looks_like_counts(M, n=200_000):
    v = M.data[:n] if sp.issparse(M) else np.asarray(M).ravel()[:n]
    v = v[np.isfinite(v)]
    return v.size > 0 and np.allclose(v, np.rint(v)) and v.min() >= 0 and v.max() > 1.5


def raw_counts(a):
    """cells x genes raw integer counts + gene names; refuses normalised/decontX data."""
    if "raw_counts" in a.layers and looks_like_counts(a.layers["raw_counts"]):
        return sp.csr_matrix(a.layers["raw_counts"]), np.asarray(a.var_names), "layers['raw_counts']"
    if "counts" in a.layers and looks_like_counts(a.layers["counts"]):
        return sp.csr_matrix(a.layers["counts"]), np.asarray(a.var_names), "layers['counts']"
    if a.raw is not None and looks_like_counts(a.raw.X):
        names = a.raw.var["feature_name"] if "feature_name" in a.raw.var else a.raw.var_names
        return sp.csr_matrix(a.raw.X), np.asarray(names), "raw.X"
    if looks_like_counts(a.X):
        names = a.var["feature_name"] if "feature_name" in a.var else a.var_names
        return sp.csr_matrix(a.X), np.asarray(names), "X"
    sys.exit("No raw integer counts found (checked layers raw_counts/counts, raw.X, X).")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", nargs="+", required=True)
    ap.add_argument("--outdir", default="prepared_TS")
    ap.add_argument("--prefix", default="TS", help="group-name prefix (TS, TMS, TMC ...)")
    ap.add_argument("--min-cells", type=int, default=1000)
    ap.add_argument("--split-donor", action="store_true", help="one group per donor")
    ap.add_argument("--select", help="CSV with columns tissue,cell_type[,donor]: only write these")
    ap.add_argument("--dry-run", action="store_true", help="inventory only (manifest.csv)")
    ap.add_argument("--exclude", nargs="*", default=[], metavar="COL=V1,V2",
                    help="drop cells whose obs COL equals any listed value, e.g. low_quality=low_quality "
                         "mix_hybrid=mix,hybrid possibly_contaminated_barcode_10x=True")
    ap.add_argument("--meta-cols", nargs="*", default=[],
                    help="extra obs columns carried into manifest.csv and <group>_cells.csv "
                         "(e.g. age sex for Tabula Muris Senis); missing ones are skipped")
    for k in CANDIDATES:
        ap.add_argument(f"--{k}-col")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    sel = None
    if a.select:
        sel = pd.read_csv(a.select).astype(str)
        sel = set(map(tuple, sel[[c for c in ["tissue", "cell_type", "donor"] if c in sel]].values))

    rows = []
    for path in a.h5ad:
        print(f"\n=== {path}")
        if path.endswith(".csv"):                   # metadata table: inventory only
            full, obs = None, pd.read_csv(path, low_memory=False)
            a.dry_run = True
        else:
            full = ad.read_h5ad(path, backed="r")
            obs = full.obs
        tcol, ccol = pick(obs, "tissue", a.tissue_col), pick(obs, "celltype", a.celltype_col)
        dcol, mcol = pick(obs, "donor", a.donor_col), pick(obs, "method", a.method_col)
        if tcol is None or ccol is None:
            sys.exit(f"cannot find tissue/cell-type columns in {list(obs.columns)}")
        print(f"columns: tissue={tcol} cell_type={ccol} donor={dcol} method={mcol}")
        xcols = [c for c in a.meta_cols if c in obs.columns and c not in (tcol, ccol, dcol)]
        if set(a.meta_cols) - set(xcols) - {tcol, ccol, dcol}:
            print("  meta columns not found (skipped):", sorted(set(a.meta_cols) - set(xcols) - {tcol, ccol, dcol}))

        keep = obs[ccol].notna() & ~obs[ccol].astype(str).isin(["", "nan", "NA", "unknown", "unassigned"])
        for rule in a.exclude:
            col, vals = rule.split("=", 1)
            if col not in obs.columns:
                sys.exit(f"--exclude column '{col}' not in obs")
            bad = obs[col].astype(str).isin(vals.split(","))
            print(f"exclude {col} in {vals.split(',')}: {int((keep & bad).sum())} cells")
            keep &= ~bad
        if mcol:
            meth = obs[mcol].astype(str)
            print("methods present:", dict(meth.value_counts()))
            keep &= meth.str.contains(DROPLET)
        obs_k = obs[keep.values]

        for tissue in sorted(obs_k[tcol].astype(str).unique()):
            tmask = keep.values & (obs[tcol].astype(str) == tissue).values
            to = obs[tmask]
            keys = [ccol] + ([dcol] if a.split_donor and dcol else [])
            sizes = to.groupby(keys, observed=True).size()
            big = sizes[sizes >= a.min_cells]
            # inventory rows (every group, also the small ones, for transparency)
            for k, n in sizes.items():
                k = k if isinstance(k, tuple) else (k,)
                sub = to[(to[ccol].astype(str) == str(k[0])).values]
                if a.split_donor and dcol:
                    sub = sub[(sub[dcol].astype(str) == str(k[1])).values]
                rows.append({
                    "tissue": tissue, "cell_type": str(k[0]),
                    "donor": str(k[1]) if len(k) > 1 else "pooled",
                    "n_cells": int(n),
                    "n_donors": int(sub[dcol].nunique()) if dcol else np.nan,
                    "max_cells_one_donor": int(sub[dcol].value_counts().max()) if dcol else np.nan,
                    "passes_min_cells": bool(n >= a.min_cells), "written": False,
                    "source": os.path.basename(path),
                    **{c: ";".join(sorted(sub[c].astype(str).unique())) for c in xcols}})
            if a.dry_run or big.empty:
                continue
            wanted = []
            for k in big.index:
                k = k if isinstance(k, tuple) else (k,)
                tag = (tissue, str(k[0])) + ((str(k[1]),) if len(k) > 1 else ())
                if sel is None or tag in sel or tag[:2] in sel:
                    wanted.append(k)
            if not wanted:
                continue

            print(f"[{tissue}] loading {tmask.sum()} droplet cells ...")
            A = full[tmask].to_memory()
            X, genes, src = raw_counts(A)
            gk = np.asarray(X.sum(axis=0)).ravel() > 0
            X, genes = X[:, gk], genes[gk]
            symcol = next((c for c in ["name", "gene_symbol", "feature_name"] if c in A.var.columns), None)
            symbols = np.asarray(A.var[symcol].astype(str))[gk] if symcol and src != "raw.X" else None
            print(f"  counts from {src}; {gk.sum()} genes non-zero in tissue")
            for k in wanted:
                m = (A.obs[ccol].astype(str) == str(k[0])).values
                if len(k) > 1:
                    m &= (A.obs[dcol].astype(str) == str(k[1])).values
                gid = "__".join(sanitize(p) for p in [a.prefix, tissue, *k])
                d = os.path.join(a.outdir, gid)
                os.makedirs(d, exist_ok=True)
                sub = X[m].T.tocsr().astype(np.int64)
                mmwrite(os.path.join(d, f"{gid}_umi_counts.mtx"), sub, field="integer", symmetry="general")
                gdf = pd.DataFrame({"gene": genes})       # Julia reads column 1 only
                if symbols is not None and not np.array_equal(symbols, genes.astype(str)):
                    gdf["symbol"] = symbols                  # e.g. lemur var['name'] for ortholog matching
                gdf.to_csv(os.path.join(d, f"{gid}_genes.csv"), index=False)
                meta = pd.DataFrame({"cell": A.obs_names[m], "tissue": tissue, "cell_type": str(k[0])})
                if dcol:
                    meta["donor"] = A.obs[dcol].values[m]
                for c in xcols:
                    meta[c] = A.obs[c].values[m]
                meta["n_umis"] = np.asarray(sub.sum(axis=0)).ravel()          # all genes kept (zero-in-tissue dropped)
                meta["n_genes_detected"] = np.asarray((sub > 0).sum(axis=0)).ravel()
                meta.to_csv(os.path.join(d, f"{gid}_cells.csv"), index=False)
                for r in rows:
                    if (r["tissue"], r["cell_type"]) == (tissue, str(k[0])) and \
                       (len(k) == 1 or r["donor"] == str(k[1])):
                        r["written"], r["group_id"] = True, gid
                print(f"    wrote {gid}: {sub.shape[0]} genes x {sub.shape[1]} cells")
            del A, X

    man = pd.DataFrame(rows).sort_values(["passes_min_cells", "n_cells"], ascending=False)
    out = os.path.join(a.outdir, "manifest.csv")
    man.to_csv(out, index=False)
    ok = man[man.passes_min_cells]
    print(f"\nWrote {out}: {len(man)} groups, {len(ok)} with >= {a.min_cells} droplet cells")
    if len(ok):
        show = ["tissue", "cell_type", "donor", *[c for c in a.meta_cols if c in ok], "n_cells", "n_donors", "max_cells_one_donor"]
        print(ok[show]
              .head(60).to_string(index=False))


if __name__ == "__main__":
    main()
