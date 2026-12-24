#!/usr/bin/env python3
"""
go_expr_control.py -- expression-level control for the GO tertile analysis (Fig 7, S10 Fig).

Re-runs exactly the test of go_tertile_enrichment.py (same GO files, same background, same Fisher test,
same Benjamini-Hochberg correction within group x tertile, same 5..500 size window, same 12% broad-term rule),
but forms the f2 tertiles in three ways:
  f2      : tertiles of f2 within the group (the original analysis; reproduces Fig 7)
  decile  : genes are first binned into deciles of mean UMI count within the group, and f2 tertiles are formed
            within each decile, so the low, mid and high tertiles have the same distribution of expression
  resid   : tertiles of the residual of logit(f2) after a cubic regression on log(mean UMI count) within the group

Usage: python go_expr_control.py --go-script go_tertile_enrichment.py --go-data GO_data \
           --gene-file TS_gene_f2.csv.gz --out outdir
"""
import argparse, importlib.util, os, sys, time
import numpy as np
import pandas as pd
from scipy import sparse

ap = argparse.ArgumentParser()
ap.add_argument("--go-script", required=True)
ap.add_argument("--go-data", required=True)
ap.add_argument("--gene-file", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--min-genes", type=int, default=800)
ap.add_argument("--n-bins", type=int, default=10)
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)

spec = importlib.util.spec_from_file_location("gte", args.go_script)
gte = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gte)
TERT = gte.TERTILES


def tert_f2(f2, mean):
    return gte.tertiles(f2)


def tert_decile(f2, mean, n_bins=args.n_bins):
    r = pd.Series(np.log(mean)).rank(method="first").to_numpy()
    b = np.floor((r - 1) * n_bins / len(r)).astype(int)
    out = np.empty(len(f2), int)
    for k in range(n_bins):
        idx = np.flatnonzero(b == k)
        out[idx] = gte.tertiles(f2[idx])
    return out


def tert_resid(f2, mean):
    y = np.log(f2 / (1 - f2))
    x = np.log(mean)
    xs = (x - x.mean()) / x.std()
    X = np.column_stack([np.ones_like(xs), xs, xs ** 2, xs ** 3])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return gte.tertiles(y - X @ beta)


MODES = {"f2": tert_f2, "decile": tert_decile, "resid": tert_resid}

# --- GO annotations (identical to run_enrichment)
gte.log("reading GO")
names, ns, parents, alt = gte.read_obo(os.path.join(args.go_data, "go-basic.obo"))
anc = gte.ancestor_closure(parents, names)
direct, n_lines = gte.read_gaf(os.path.join(args.go_data, "goa_human.gaf.gz"), ["BP"], False, alt)
annotated = {}
for sym, terms in direct.items():
    full = set()
    for t in terms:
        full |= anc.get(t, set())
    full = {t for t in full if ns.get(t) == "biological_process" and t not in gte.ROOTS}
    if full:
        annotated[sym] = full

df = pd.read_csv(args.gene_file)
df = df[np.isfinite(df["f2"]) & (df["f2"] > 0) & (df["f2"] < 1) & (df["Mean_Obs"] > 0)].copy()
size = df.groupby("group", sort=False).size()
groups = [g for g in size.index if size[g] >= args.min_genes]
df = df[df["group"].isin(groups)]
gmap, map_tab = gte.build_mapper("human", df, args.go_data, annotated)
df["go_symbol"] = df["Gene"].map(gmap)
gte.log(f"{len(groups)} groups; gene names mapped {map_tab['go_symbol'].notna().mean():.1%}")

universe = sorted(set(df["go_symbol"].dropna()))
terms = sorted(set().union(*(annotated[s] for s in universe)))
t_idx = {t: i for i, t in enumerate(terms)}
u_idx = {s: i for i, s in enumerate(universe)}
rr, cc = [], []
for s in universe:
    for t in annotated[s]:
        rr.append(u_idx[s]); cc.append(t_idx[t])
M = sparse.csr_matrix((np.ones(len(rr), np.int32), (rr, cc)), shape=(len(universe), len(terms)))
terms_arr = np.array(terms)

summary_rows = []
for mode, fn in MODES.items():
    recs, mem_rows = [], []
    for gname in groups:
        sub = df[df["group"] == gname]
        tert = fn(sub["f2"].to_numpy(), sub["Mean_Obs"].to_numpy())
        mem = pd.DataFrame({"group": gname, "Gene": sub["Gene"].to_numpy(), "go_symbol": sub["go_symbol"].to_numpy(),
                            "f2": sub["f2"].to_numpy(), "tertile": np.array(TERT)[tert],
                            "Mean_Obs": sub["Mean_Obs"].to_numpy()})
        mem_rows.append(mem)
        tst = (mem.dropna(subset=["go_symbol"]).sort_values("Mean_Obs", ascending=False)
               .drop_duplicates("go_symbol"))
        rows = np.array([u_idx[s] for s in tst["go_symbol"]], dtype=int)
        tk = tst["tertile"].map({t: i for i, t in enumerate(TERT)}).to_numpy()
        n = len(rows)
        Ms = M[rows]
        K = np.asarray(Ms.sum(axis=0)).ravel()
        ok = np.flatnonzero((K >= 5) & (K <= 500))
        Mok = Ms[:, ok].tocsc()
        for k, tname in enumerate(TERT):
            ind = (tk == k).astype(np.int32)
            a = np.asarray(Mok.T @ ind).ravel()
            recs.append(pd.DataFrame({"group": gname, "tertile": tname, "term": terms_arr[ok],
                                      "n": n, "K": K[ok], "m": int(ind.sum()), "a": a}))
    t = gte.per_group_stats(pd.concat(recs, ignore_index=True))
    t["name"] = t["term"].map(names)
    t["significant"] = (t["Benjamini"] < 0.05) & (t["a"] > t["expected"])
    t["specific"] = (t["K"] / t["n"]) <= 0.12
    t["mode"] = mode
    t.to_csv(os.path.join(args.out, f"go_{mode}.csv.gz"), index=False, float_format="%.6g")
    mem = pd.concat(mem_rows, ignore_index=True)
    mem["mode"] = mode
    mem.to_csv(os.path.join(args.out, f"members_{mode}.csv.gz"), index=False)
    cnt = (t[t.significant & t.specific].groupby(["group", "tertile"]).size().unstack(fill_value=0)
           .reindex(index=groups, columns=TERT, fill_value=0))
    # mean expression per tertile (median over groups of the tertile's median mean count)
    me = mem.groupby(["group", "tertile"])["Mean_Obs"].median().unstack()[TERT]
    row = {"mode": mode}
    for tn in TERT:
        row[f"median_sig_{tn}"] = cnt[tn].median()
        row[f"median_meanUMI_{tn}"] = me[tn].median()
    summary_rows.append(row)
    gte.log(f"{mode}: median significant terms per group (low/mid/high) = "
            f"{cnt['low'].median()}/{cnt['mid'].median()}/{cnt['high'].median()}; "
            f"median of tertile median mean UMI = {me['low'].median():.2f}/{me['mid'].median():.2f}/{me['high'].median():.2f}")
pd.DataFrame(summary_rows).to_csv(os.path.join(args.out, "summary_by_mode.csv"), index=False)
gte.log("done")
