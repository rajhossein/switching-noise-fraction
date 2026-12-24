#!/usr/bin/env python3
"""
p_sensitivity.py -- sensitivity of the switching-noise fraction f2 to the assumed capture efficiency p.

Why no refitting is needed
  Capture only rescales the Poisson rate, so the fitted kon, koff (hence alpha = 1/koff, beta = 1/kon) and
  keff = p*gamma do not depend on p. Only gamma = keff/p does. For every p on a grid this script therefore
  recomputes f2 gene by gene from the fitted (kon, koff, keff) with the closed form (Eq 12) and repeats the
  summaries used in the paper.

What it computes, at every p
  A  group-median f2 (and P25, P75) of every group
  B  within-group Spearman r_s between f2 at p and f2 at the atlas's reference p (does the gene order move?)
  C  median Spearman r_s and Lin's CCC over pairs of groups, for EXACTLY the pairs and categories of Fig 6
     (read from cross_species/cross_pairs.csv, written by cross_species.py), with the same gene keys
     (upper-case symbol; median over duplicate keys), the same threshold of >= 50 shared genes and the
     same W1 (mean |quantile difference| on 100 levels):
        replicate (same species, tissue, cell type)
        same cell type, other tissue
        other cell type, same species
        same cell type, other species
        other cell type, other species
     The only difference from Fig 6 is that f2 is computed at the same p for all three atlases.
  D  ceiling: f2 / f2max per gene, with f2max(alpha, beta) = lim_{gamma->inf} f2 (Eq 14), which does not
     depend on p. Group median of f2/f2max and fraction of genes within 10% of the ceiling (f2/f2max >= 0.9).
     The ceiling is reported in the printed summary and the csv files, not drawn in the figure.
  (csv only) median |dP25|, |dP50|, |dP75| and Wasserstein-1 distance over the same pairs

Inputs (per atlas)
  --ts / --tms / --tmc  gene-level tables, one row per gene per group, e.g. TS_gene_f2.csv.gz.
  Required columns: group, Gene and EITHER kon, koff, keff (rates in units of 1/T_M, as fitted)
                    OR alpha, beta, gamma together with --p-fit-<atlas> (the p used to compute gamma).
  Column names can be changed with --col-* options. Optional: symbol (TMC: annotated symbol, used as the
  gene key where present), grouping (TMS: age / mouse; filtered with --tms-grouping).
  --fig6-pairs          cross_pairs.csv written by cross_species.py (run that first).

Outputs (in --out, default p_sensitivity/)
  p_sens_group_percentiles.csv   atlas, group, p, P25, P50, P75, frac_gt_0.5, ratio_P25/P50/P75 (f2/f2max),
                                 frac_ratio_ge_0.9, f2max_P50 (p-independent)
  p_sens_ceiling_pooled.csv      atlas, p, median f2/f2max over all genes, fraction within 10% of the ceiling
  p_sens_within_group_rank.csv   atlas, group, p, spearman vs reference p
  p_sens_pairs.csv               every pair x p: category, |dP25|, |dP50|, |dP75|, W1, r_s, CCC, shared genes
  p_sens_pair_summary.csv        median over pairs per category x p (the numbers to quote)
  p_sens_pair_summary_by_atlas.csv  the same, split by atlas pair (e.g. TS-TMS)
  fig_p_sensitivity.pdf          three-panel supplementary figure (A level, B order, C pairs),
                                 drawn at print size (6.3 in wide; include at natural size)
  gene_f2_p<p>/<A>_gene_f2.csv.gz  (with --write-gene-tables) f2 at selected p, same format as the input,
                                   so go_tertile_enrichment.py --gene-file ... can be rerun at the ends of the range

Usage (from the repository root, after cross_species.py)
  python p_sensitivity.py
  python p_sensitivity.py --self-test                                  # check the f2 formula and exit
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ATLAS_INFO = {                       # reference p, chemistry, colour (as in the paper's species figure)
    "TS":  dict(p_ref=0.20, label="human (TS, 10x v3)",        color="#2a78d6", species="human"),
    "TMS": dict(p_ref=0.15, label="mouse (TMS, 10x v2)",       color="#eb6834", species="mouse"),
    "TMC": dict(p_ref=0.15, label="mouse lemur (TMC, 10x v2)", color="#1baf7a", species="lemur"),
}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
QGRID = np.linspace(0.005, 0.995, 100)          # quantile levels of W1, as in cross_species.py
# Fig 6 categories (cross_species.py names) -> labels used here, in order of increasing biological distance;
# the labels are the same as in the Fig 6 key
FIG6_TO_S11 = {
    "within: replicate": "replicate (same species, tissue, cell type)",
    "within: same type, other tissue": "same cell type, other tissue",
    "within: other type": "other cell type, same species",
    "across: same type": "same cell type, other species",
    "across: other type": "other cell type, other species",
}
CATEGORY_ORDER = list(FIG6_TO_S11.values())


# ----------------------------------------------------------------------------- f2
def _h(x):
    """h(x) = 1/x - 1/(e^x - 1), computed without cancellation (0 < h < 1/2)."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    small = x < 1e-4
    xs = x[small]
    out[small] = 0.5 - xs / 12 + xs ** 3 / 720
    xl = x[~small]
    em = np.expm1(np.minimum(xl, 700.0))
    out[~small] = np.where(xl > 700, 1 / xl, (em - xl) / (xl * em))
    return out


def f2_closed(alpha, beta, gamma):
    """Switching-noise fraction of the telegraph model, Eq (12), in a form that neither overflows nor cancels:
       f2 = gamma*beta*(alpha+beta)*[h(alpha)+h(beta)] * A*B / (C*P),
       A = 1-e^-alpha, B = 1-e^-beta, C = 1-e^-(alpha+beta),
       P = alpha^2(beta+1) + alpha*beta(beta*gamma+beta+2) + beta^2."""
    a, b, g = (np.asarray(v, float) for v in (alpha, beta, gamma))
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    P = a ** 2 * (b + 1) + a * b * (b * g + b + 2) + b ** 2
    return g * b * (a + b) * (_h(a) + _h(b)) * A * B / (C * P)


def f2max_closed(alpha, beta):
    """gamma-independent ceiling of f2, Eq (14): lim_{gamma->inf} f2 = (alpha+beta)[h(alpha)+h(beta)] A*B / (alpha*beta*C)."""
    a, b = (np.asarray(v, float) for v in (alpha, beta))
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    return (a + b) * (_h(a) + _h(b)) * A * B / (a * b * C)


def self_test():
    try:
        import mpmath as mp
    except ImportError:
        sys.exit("self-test needs mpmath (pip install mpmath)")
    mp.mp.dps = 40

    def ref(a, b, g):
        a, b, g = mp.mpf(a), mp.mpf(b), mp.mpf(g)
        u, v = mp.expm1(a), mp.expm1(b)
        num = g * (a + b) * ((a + b) * u * v - a * b * (u + v))
        den = a * mp.expm1(a + b) * (a ** 2 * (b + 1) + a * b * (b * g + b + 2) + b ** 2)
        return float(num / den)

    rng = np.random.default_rng(1)
    a = np.exp(rng.uniform(-7.5, 7.5, 3000))
    b = np.exp(rng.uniform(-7.5, 7.5, 3000))
    g = np.exp(rng.uniform(-7, 15, 3000))
    got = f2_closed(a, b, g)
    want = np.array([ref(*x) for x in zip(a, b, g)])
    rel = np.abs(got - want) / np.maximum(want, 1e-300)
    print(f"self-test: {len(a)} random points, max relative error {rel.max():.2e}, "
          f"f2 range [{want.min():.3g}, {want.max():.3g}]")
    al, gm = 0.7, 50.0                                   # plateau check, Eq (13)
    plat = gm * (np.exp(al) - 1 - al) / (al * np.exp(al) * (al * (gm + 1) + 1))
    print(f"plateau beta->inf: formula {plat:.10f}, f2(beta=1e4) {f2_closed(al, 1e4, gm):.10f}")

    def ref_max(a, b):                                   # ceiling check, Eq (14)
        a, b = mp.mpf(a), mp.mpf(b)
        u, v = mp.expm1(a), mp.expm1(b)
        return float((a + b) * ((a + b) * u * v - a * b * (u + v)) / (a ** 2 * b ** 2 * mp.expm1(a + b)))
    gotm = f2max_closed(a, b)
    wantm = np.array([ref_max(*x) for x in zip(a, b)])
    relm = np.abs(gotm - wantm) / np.maximum(wantm, 1e-300)
    print(f"f2max: max relative error {relm.max():.2e}; f2 < f2max everywhere: {bool(np.all(got <= gotm * (1 + 1e-12)))}")
    if rel.max() > 1e-9 or relm.max() > 1e-9:
        sys.exit("self-test FAILED")
    print("self-test passed")


# ----------------------------------------------------------------------------- inputs
def gene_key(df, col_gene):
    """Gene key exactly as cross_species.py: annotated symbol where present (TMC), else Gene; upper case."""
    sym = df[col_gene].astype(str)
    if "symbol" in df.columns and df["symbol"].notna().any():
        sym = df["symbol"].astype(str).where(df["symbol"].notna(), sym)
    return sym.str.upper().to_numpy()


def load_atlas(name, path, args):
    df = pd.read_csv(path)
    c = args
    if name == "TMS" and args.tms_grouping != "all" and "grouping" in df.columns:
        df = df[df["grouping"] == args.tms_grouping]
    need = {c.col_group, c.col_gene}
    missing = need - set(df.columns)
    if missing:
        sys.exit(f"{path}: missing columns {missing}")
    if {c.col_kon, c.col_koff, c.col_keff} <= set(df.columns):
        kon, koff, keff = (df[x].to_numpy(float) for x in (c.col_kon, c.col_koff, c.col_keff))
    elif {c.col_alpha, c.col_beta, c.col_gamma} <= set(df.columns):
        p_fit = getattr(args, f"p_fit_{name.lower()}")
        if p_fit is None:
            sys.exit(f"{path} has alpha/beta/gamma but no keff: pass --p-fit-{name.lower()} (the p used for gamma)")
        kon = 1 / df[c.col_beta].to_numpy(float)
        koff = 1 / df[c.col_alpha].to_numpy(float)
        keff = df[c.col_gamma].to_numpy(float) * p_fit
    else:
        sys.exit(f"{path}: need columns {c.col_kon},{c.col_koff},{c.col_keff} or "
                 f"{c.col_alpha},{c.col_beta},{c.col_gamma}")
    out = pd.DataFrame({"group": df[c.col_group].astype(str).to_numpy(),
                        "Gene": df[c.col_gene].astype(str).to_numpy(),
                        "key": gene_key(df, c.col_gene),
                        "alpha": 1 / koff, "beta": 1 / kon, "keff": keff})
    for extra in ("Mean_Obs", "symbol", "grouping"):
        if extra in df.columns:
            out[extra] = df[extra].to_numpy()
    ok = np.isfinite(out[["alpha", "beta", "keff"]]).all(axis=1) & (out[["alpha", "beta", "keff"]] > 0).all(axis=1)
    if (~ok).sum():
        print(f"[{name}] dropped {(~ok).sum()} rows with missing or non-positive rates")
    out = out[ok].drop_duplicates(["group", "Gene"]).reset_index(drop=True)
    print(f"[{name}] {out['group'].nunique()} groups, {len(out):,} gene x group rows")
    return out


def fig6_pairs(path, groups_present):
    """The pairs of Fig 6, read from cross_species.py's output, so the two figures cannot drift apart."""
    if not os.path.exists(path):
        sys.exit(f"{path} not found: run cross_species.py first (or pass --fig6-pairs)")
    P = pd.read_csv(path)
    if "used" in P:                                  # the pairs drawn in Fig 6 (>= 50 shared genes)
        P = P[P["used"].astype(str).str.lower().isin(["true", "1"])]
    else:
        sys.exit(f"{path} has no 'used' column: rerun the current cross_species.py")
    P = P[["group_a", "group_b", "category"]]        # explicit order (usecols would keep the file's order)
    unknown = set(P.category) - set(FIG6_TO_S11)
    if unknown:
        sys.exit(f"{path}: unknown categories {unknown}")
    keep = P.group_a.isin(groups_present) & P.group_b.isin(groups_present)
    if (~keep).any():
        print(f"WARNING: {int((~keep).sum())} Fig 6 pairs use groups that are not in the gene tables; left out")
    P = P[keep]
    print("Fig 6 pairs: " + ", ".join(f"{FIG6_TO_S11[k]} {v}" for k, v in P.category.value_counts().items()))
    return [(a, b, FIG6_TO_S11[c]) for a, b, c in P.itertuples(index=False)]


# ----------------------------------------------------------------------------- statistics
def ccc(x, y):
    mx, my = x.mean(), y.mean()
    vx, vy = x.var(), y.var()
    sxy = ((x - mx) * (y - my)).mean()
    d = vx + vy + (mx - my) ** 2
    return 2 * sxy / d if d > 0 else np.nan


def pair_stats(s1, s2, min_shared):
    """As cross_species.py: W1 on the quantile grid; r_s and CCC over >= min_shared shared gene keys."""
    v1, v2 = s1.to_numpy(), s2.to_numpy()
    q1, q2 = np.percentile(v1, [25, 50, 75]), np.percentile(v2, [25, 50, 75])
    out = {"dP25": abs(q1[0] - q2[0]), "dP50": abs(q1[1] - q2[1]), "dP75": abs(q1[2] - q2[2]),
           "W1": float(np.mean(np.abs(np.quantile(v1, QGRID) - np.quantile(v2, QGRID))))}
    sh = s1.index.intersection(s2.index)
    out["shared"] = len(sh)
    if len(sh) >= min_shared:
        x, y = s1.loc[sh].to_numpy(), s2.loc[sh].to_numpy()
        out["rs"] = stats.spearmanr(x, y).statistic
        out["CCC"] = ccc(x, y)
    else:
        out["rs"] = out["CCC"] = np.nan
    return out


# ----------------------------------------------------------------------------- main loop
def run(args):
    files = {"TS": args.ts, "TMS": args.tms, "TMC": args.tmc}
    for A, f in list(files.items()):
        if f and not os.path.exists(f):
            print(f"[{A}] {f} not found: skipped")
            files[A] = None
    data = {A: load_atlas(A, f, args) for A, f in files.items() if f}
    if not data:
        sys.exit("give at least one of --ts, --tms, --tmc")
    for A in data:
        if getattr(args, f"p_ref_{A.lower()}") is not None:
            ATLAS_INFO[A]["p_ref"] = getattr(args, f"p_ref_{A.lower()}")
    os.makedirs(args.out, exist_ok=True)

    marks = np.array([ATLAS_INFO[A]["p_ref"] for A in data] + [float(x) for x in args.p_mark.split(",") if x]
                     + list(args.band))
    grid = np.geomspace(args.p_min, args.p_max, args.n_p)
    grid = grid[[np.min(np.abs(np.log(g / marks))) > 0.04 for g in grid]]   # drop grid points next to a mark
    p_grid = np.unique(np.round(np.concatenate([grid, marks]), 6))

    atlas_of = {g: A for A, d in data.items() for g in d["group"].unique()}
    pairs = fig6_pairs(args.fig6_pairs, set(atlas_of))

    # f2 at the reference p of each atlas (for the within-group rank check)
    for A, d in data.items():
        d["f2_ref"] = f2_closed(d["alpha"], d["beta"], d["keff"] / ATLAS_INFO[A]["p_ref"])
        d["f2max"] = f2max_closed(d["alpha"], d["beta"])           # does not depend on p

    write_ps = [float(x) for x in args.write_gene_tables.split(",") if x] if args.write_gene_tables else []
    perc, rank, prs = [], [], []
    ratio_all = {}                                         # (atlas, p) -> f2/f2max of every gene x group
    for p in p_grid:
        series = {}
        for A, d in data.items():
            f2 = f2_closed(d["alpha"], d["beta"], d["keff"] / p)
            keys = d["key"].to_numpy()
            for g, idx in d.groupby("group").indices.items():
                v = f2[idx]
                q = np.percentile(v, [25, 50, 75])
                r = v / d["f2max"].to_numpy()[idx]
                qr = np.percentile(r, [25, 50, 75])
                perc.append((A, g, p, *q, float((v > 0.5).mean()), *qr, float((r >= 0.9).mean()),
                             float(np.median(d["f2max"].to_numpy()[idx]))))
                rank.append((A, g, p, stats.spearmanr(v, d["f2_ref"].to_numpy()[idx]).statistic))
                # gene profile on the shared key, median over duplicate keys (as in Fig 6)
                series[g] = pd.Series(v, index=keys[idx]).groupby(level=0).median()
            ratio_all[(A, p)] = f2 / d["f2max"].to_numpy()
            if any(np.isclose(p, w) for w in write_ps):
                wd = os.path.join(args.out, f"gene_f2_p{p:g}")
                os.makedirs(wd, exist_ok=True)
                o = d.drop(columns=["f2_ref", "key"]).assign(p=p, gamma=d["keff"] / p, f2=f2,
                                                            f2_over_f2max=f2 / d["f2max"])
                if "Mean_Obs" not in o:
                    o["Mean_Obs"] = 1.0                      # go_tertile_enrichment.py requires the column
                o.to_csv(os.path.join(wd, f"{A}_gene_f2.csv.gz"), index=False, float_format="%.6g")
        for a, b, cat in pairs:
            st = pair_stats(series[a], series[b], args.min_shared)
            scope = "-".join(sorted({atlas_of[a], atlas_of[b]}))
            prs.append(dict(p=p, scope=scope, pair_type=cat, group1=a, group2=b, **st))
        print(f"  p = {p:.4g} done")

    perc = pd.DataFrame(perc, columns=["atlas", "group", "p", "P25", "P50", "P75", "frac_gt_0.5",
                                       "ratio_P25", "ratio_P50", "ratio_P75", "frac_ratio_ge_0.9", "f2max_P50"])
    pooled = pd.DataFrame([(A, p, np.median(r), float((r >= 0.9).mean())) for (A, p), r in ratio_all.items()],
                          columns=["atlas", "p", "ratio_median_all_genes", "frac_ratio_ge_0.9_all_genes"])
    pooled.to_csv(os.path.join(args.out, "p_sens_ceiling_pooled.csv"), index=False, float_format="%.6g")
    rank = pd.DataFrame(rank, columns=["atlas", "group", "p", "spearman_vs_ref"])
    prs = pd.DataFrame(prs)
    short = prs[prs["rs"].isna()]                      # should be none: Fig 6 pairs share >= min_shared genes
    if len(short):
        print(f"WARNING: {short[['group1', 'group2']].drop_duplicates().shape[0]} Fig 6 pairs share fewer than "
              f"{args.min_shared} genes here (n of S11C will differ from Fig 6)")
    agg = dict(n_pairs=("W1", "size"), n_rs=("rs", "count"), dP25=("dP25", "median"), dP50=("dP50", "median"),
               dP75=("dP75", "median"), W1=("W1", "median"), rs=("rs", "median"), CCC=("CCC", "median"))
    summ = prs.groupby(["pair_type", "p"]).agg(**agg).reset_index()
    order = [c for c in CATEGORY_ORDER if c in set(summ["pair_type"])]
    summ["pair_type"] = pd.Categorical(summ["pair_type"], order, ordered=True)
    summ = summ.sort_values(["pair_type", "p"])
    detail = prs.groupby(["scope", "pair_type", "p"]).agg(**agg).reset_index()
    detail.to_csv(os.path.join(args.out, "p_sens_pair_summary_by_atlas.csv"), index=False, float_format="%.6g")
    perc.to_csv(os.path.join(args.out, "p_sens_group_percentiles.csv"), index=False, float_format="%.6g")
    rank.to_csv(os.path.join(args.out, "p_sens_within_group_rank.csv"), index=False, float_format="%.6g")
    prs.to_csv(os.path.join(args.out, "p_sens_pairs.csv"), index=False, float_format="%.6g")
    summ.to_csv(os.path.join(args.out, "p_sens_pair_summary.csv"), index=False, float_format="%.6g")
    report(perc, rank, summ, data, args, pooled)
    figure(perc, rank, summ, data, args)


# ----------------------------------------------------------------------------- report
def report(perc, rank, summ, data, args, pooled):
    lo, hi = args.band
    print("\nmedian over groups of the group-median f2:")
    t = perc.groupby(["atlas", "p"])["P50"].median().unstack(0)
    print(t.loc[[p for p in t.index if p in (lo, hi) or any(np.isclose(p, ATLAS_INFO[A]["p_ref"]) for A in data)
                 or np.isclose(p, args.p_min) or np.isclose(p, args.p_max)]].round(3).to_string())
    pick = lambda t: t.loc[[p for p in t.index if any(np.isclose(p, x) for x in (lo, hi, args.p_min, args.p_max))
                            or any(np.isclose(p, ATLAS_INFO[A]["p_ref"]) for A in data)]]
    print("\nceiling f2max (p-independent): median over groups of the group-median f2max: "
          + ", ".join(f"{A} {perc[perc.atlas == A].groupby('group')['f2max_P50'].first().median():.3f}" for A in data))
    print("\nf2/f2max, median over all genes of an atlas (paper, human at p = 0.2: 0.84):")
    print(pick(pooled.pivot(index="p", columns="atlas", values="ratio_median_all_genes")).round(3).to_string())
    print("\nfraction of all genes within 10% of the ceiling, f2/f2max >= 0.9 (paper, human at p = 0.2: 0.35):")
    print(pick(pooled.pivot(index="p", columns="atlas", values="frac_ratio_ge_0.9_all_genes")).round(3).to_string())
    print("\nf2/f2max, median over groups of the group median:")
    print(pick(perc.groupby(["atlas", "p"])["ratio_P50"].median().unstack(0)).round(3).to_string())
    band = rank[(rank["p"] >= lo - 1e-9) & (rank["p"] <= hi + 1e-9)]
    print(f"\nwithin-group Spearman vs reference p, over {lo:g} <= p <= {hi:g}: "
          + ", ".join(f"{A} min {band[band.atlas == A]['spearman_vs_ref'].min():.3f} "
                      f"median {band[band.atlas == A]['spearman_vs_ref'].median():.3f}" for A in data))
    print("\npairs per category (all / with r_s, i.e. >= "
          f"{args.min_shared} shared genes; should match Fig 6D and 6E):")
    print(summ.groupby("pair_type", observed=True)[["n_pairs", "n_rs"]].max().to_string())
    sel = [p for p in sorted(summ["p"].unique())
           if any(np.isclose(p, x) for x in (lo, hi, args.p_min, args.p_max, 0.15, 0.2))]
    print("\nmedian r_s by category (rows) at selected p (columns):")
    print(summ[summ["p"].isin(sel)].pivot(index="pair_type", columns="p", values="rs").round(3).to_string())
    print("\nmedian W1 by category:")
    print(summ[summ["p"].isin(sel)].pivot(index="pair_type", columns="p", values="W1").round(3).to_string())
    print("\nmedian |dP50| by category:")
    print(summ[summ["p"].isin(sel)].pivot(index="pair_type", columns="p", values="dP50").round(3).to_string())
    # is the ordering of categories the same everywhere in the band?
    b = summ[(summ["p"] >= lo - 1e-9) & (summ["p"] <= hi + 1e-9)]
    for metric, desc in (("rs", False), ("W1", True)):
        orders = b.groupby("p", observed=True).apply(
            lambda x: tuple(x.sort_values(metric, ascending=desc)["pair_type"].astype(str)))
        print(f"\nordering of pair categories by median {metric} (most similar first) is "
              f"{'the same' if orders.nunique() == 1 else 'NOT the same'} at every p in [{lo:g}, {hi:g}]")
        for o in dict.fromkeys(orders.tolist()):
            ps = [p for p, v in orders.items() if v == o]
            print(f"  p in {[round(float(x), 3) for x in ps]}: " + " > ".join(o))


# ----------------------------------------------------------------------------- figure
# Drawn at its printed size, FIG_W x FIG_H inches (6.3 in wide, as all supporting-information figures), in the
# same style as every other figure of the manuscript: Arial, 8 pt text, 7.5 pt tick labels, 12 pt panel letters.
# Include it at natural size:  \includegraphics{fig_p_sensitivity.pdf}
FIG_W, FIG_H = 6.3, 5.4
FS_PANEL = 12


def figure(perc, rank, summ, data, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({                     # figure style: the same in every figure script of the manuscript
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold", "mathtext.cal": "sans", "mathtext.sf": "sans", "mathtext.default": "regular",
        "axes.unicode_minus": False,
        "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 8,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5})

    lo, hi = args.band
    fig = plt.figure(figsize=(FIG_W, FIG_H), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, hspace=0.04, wspace=0.04)
    gs = fig.add_gridspec(2, 2)
    axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 0])
    axL = fig.add_subplot(gs[1, 1])                  # the two keys, beside panel C
    axL.set_axis_off()

    def deco(ax, ylab):
        ax.set_xscale("log")
        ax.axvspan(lo, hi, color="#f2f1ed", zorder=0, lw=0)
        for A in data:
            ax.axvline(ATLAS_INFO[A]["p_ref"], color=ATLAS_INFO[A]["color"], lw=0.7, ls=(0, (3, 2)), zorder=1)
        ax.set_xlabel("assumed capture efficiency $p$", color=INK2, labelpad=1)
        ax.set_ylabel(ylab, color=INK2)
        ax.tick_params(colors=INK2)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xticks([0.03, 0.1, 0.3, 1])
        ax.grid(color=GRID, lw=0.4, zorder=0)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(GRID)

    # A: group-median f2 vs p
    for A in data:
        x = perc[perc.atlas == A]
        for _, gg in x.groupby("group"):
            axA.plot(gg["p"], gg["P50"], color=ATLAS_INFO[A]["color"], lw=0.35, alpha=0.25, zorder=2)
        m = x.groupby("p")["P50"].median()
        axA.plot(m.index, m.values, color=ATLAS_INFO[A]["color"], lw=1.5, zorder=3)
    deco(axA, "group median of $f_2$")
    axA.set_ylim(0, 1)
    axA.set_title("level of $f_2$", color=INK)

    # B: within-group Spearman vs reference p
    for A in data:
        x = rank[rank.atlas == A].groupby("p")["spearman_vs_ref"]
        q = x.quantile([0.0, 0.5, 1.0]).unstack()
        axB.fill_between(q.index, q[0.0], q[1.0], color=ATLAS_INFO[A]["color"], alpha=0.15, lw=0, zorder=2)
        axB.plot(q.index, q[0.5], color=ATLAS_INFO[A]["color"], lw=1.5, zorder=3)
    deco(axB, "Spearman $r_s$ with $f_2$\nat the reference $p$")
    axB.set_title("order of genes within a group\n(line: median; band: all groups)", color=INK, linespacing=1.0)

    # C: pair categories of Fig 6 (same colours: within species blues light -> dark, across species oranges)
    types = [t for t in CATEGORY_ORDER if t in set(summ["pair_type"].astype(str))]
    shade = {CATEGORY_ORDER[0]: ("#86b6ef", "-"), CATEGORY_ORDER[1]: ("#2a78d6", "-"),
             CATEGORY_ORDER[2]: ("#104281", "-"), CATEGORY_ORDER[3]: ("#f3a17b", "--"),
             CATEGORY_ORDER[4]: ("#c24a16", "--")}
    col = {t: shade[t] for t in types}
    summ = summ.assign(pair_type=summ["pair_type"].astype(str))
    for t in types:
        x = summ[summ.pair_type == t].sort_values("p")
        axC.plot(x["p"], x["rs"], color=col[t][0], ls=col[t][1], lw=1.2, marker="o", ms=1.8, zorder=3)
    deco(axC, "median Spearman $r_s$ over pairs")
    axC.set_title("gene-level agreement between groups", color=INK)

    # keys beside panel C: atlases and line styles (A, B), then pair categories (C)
    short = {"human": "human (TS)", "mouse": "mouse (TMS)", "lemur": "mouse lemur (TMC)"}
    h1 = [Line2D([], [], color=ATLAS_INFO[A]["color"], lw=1.5,
                 label=f"{short[ATLAS_INFO[A]['species']]}, reference $p$ = {ATLAS_INFO[A]['p_ref']:g}")
          for A in data]
    h1 += [Line2D([], [], color=INK2, lw=0.7, ls=(0, (3, 2)), label="dashed: reference $p$"),
           Line2D([], [], color=INK2, lw=0.4, alpha=0.6, label="thin: one group; thick: median"),
           plt.Rectangle((0, 0), 1, 1, color="#f2f1ed", label=f"{lo:g} ≤ $p$ ≤ {hi:g}")]
    leg1 = axL.legend(handles=h1, loc="upper left", frameon=False, handlelength=1.6, handletextpad=0.5,
                      labelspacing=0.2, borderaxespad=0.0, title="atlases and lines (A, B)", title_fontsize=8,
                      alignment="left")
    axL.add_artist(leg1)
    n = summ.groupby("pair_type")["n_rs"].max()          # pairs with an r_s (>= min_shared shared genes)
    as_fig6 = {CATEGORY_ORDER[0]: "replicate", CATEGORY_ORDER[1]: "same cell type, other tissue",
               CATEGORY_ORDER[2]: "other cell type, same species", CATEGORY_ORDER[3]: "same cell type, other species",
               CATEGORY_ORDER[4]: "other cell type, other species"}          # labels of the Fig 6 key
    h2 = [Line2D([], [], color=col[t][0], ls=col[t][1], lw=1.2, label=f"{as_fig6[t]} (n = {n[t]:,})")
          for t in types]
    axL.legend(handles=h2, loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, handlelength=1.6,
               handletextpad=0.5, labelspacing=0.2, borderaxespad=0.0, title="pairs of groups, as in Fig 6 (C)",
               title_fontsize=8, alignment="left")

    # panel letters at the top left of each panel and its labels
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for ax, lab in zip((axA, axB, axC), "ABC"):
        bb = inv.transform(ax.get_tightbbox(rend))
        fig.text(max(bb[0, 0], 0.002), bb[1, 1], lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left",
                 in_layout=False)

    out = os.path.join(args.out, "fig_p_sensitivity")
    fig.savefig(out + ".pdf")
    plt.close(fig)
    print(f"\nfigure -> {out}.pdf  ({FIG_W:.1f} x {FIG_H:.1f} in)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    # defaults: the gene tables of the three atlases, relative to the repository root (run from there);
    # a default file that does not exist is skipped, so a missing atlas does not stop the run
    ap.add_argument("--ts", default="Tabula_Sapiens/analysis_TS/TS_gene_f2.csv.gz")
    ap.add_argument("--tms", default="Tabula_Muris_Senis/analysis_TMS/TMS_gene_f2.csv.gz")
    ap.add_argument("--tmc", default="Tabula_Microcebus/analysis_TMC/TMC_gene_f2.csv.gz")
    ap.add_argument("--fig6-pairs", default="cross_species/cross_pairs.csv",
                    help="pairs and categories of Fig 6, written by cross_species.py")
    ap.add_argument("--out", default="p_sensitivity")
    ap.add_argument("--self-test", action="store_true", help="check the f2 formula against 40-digit arithmetic")
    # p grid
    ap.add_argument("--p-min", type=float, default=0.03)
    ap.add_argument("--p-max", type=float, default=1.0)
    ap.add_argument("--n-p", type=int, default=25, help="log-spaced p values between --p-min and --p-max")
    ap.add_argument("--p-mark", default="0.05,0.1,0.3", help="extra p values always included")
    ap.add_argument("--band", type=float, nargs=2, default=[0.05, 0.3], help="range reported as 'robust'")
    for A in ("ts", "tms", "tmc"):
        ap.add_argument(f"--p-ref-{A}", type=float, help=f"override the reference p of {A.upper()}")
        ap.add_argument(f"--p-fit-{A}", type=float, default={"ts": 0.2, "tms": 0.15, "tmc": 0.15}[A],
                        help="p used to compute gamma in the gene table (defaults: the atlas's p, TS 0.2, "
                             "TMS/TMC 0.15)")
    # columns
    for k, v in dict(group="group", gene="Gene", kon="kon", koff="koff", keff="keff",
                     alpha="alpha", beta="beta", gamma="gamma").items():
        ap.add_argument(f"--col-{k}", default=v)
    ap.add_argument("--tms-grouping", default="age", choices=["age", "mouse", "all"])
    ap.add_argument("--min-shared", type=int, default=50,
                    help="min shared genes for r_s and CCC (50, as in Fig 6)")
    ap.add_argument("--write-gene-tables", default="0.05,0.3",
                    help="comma list of p at which to write gene-level f2 tables ('' = none)")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    run(args)


if __name__ == "__main__":
    main()
