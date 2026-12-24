#!/usr/bin/env python3
"""
tms_number.py -- prints the Tabula Muris Senis numbers used in the draft, plus the bursty-regime check.

Run from the repository root:
    python numbers_in_text/tms_number.py
    python numbers_in_text/tms_number.py --gene-file other/TMS_gene_f2.csv.gz --pairs other/TMS_pair_comparisons.csv

Reads
  TMS_gene_f2.csv.gz         group, Gene, alpha, beta, gamma, f2 (Mean_Obs, grouping optional)
  TMS_group_summary.csv      optional: cell-type family and compartment
  TMS_pair_comparisons.csv   optional: level (mouse / age / cell type), spearman_f2, lin_ccc_f2, abs_diff_*, age_gap_m
Group names:  TMS__<tissue>__<cell type>__<age>m          (all mice of one age pooled)
              TMS__<tissue>__<cell type>__<age>_<sex>_<id>  (one mouse)

Sections
  1  distribution of f2 in the age-pooled groups
  2  parameter regime: how many genes are bursty, and how many fits sit at the alpha bound
  3  three-way split of the variance (shot noise, regular cycle, random switching)
  4  cell types: lowest and highest median f2
  5  the ageing series: median f2 at every age, change from youngest to oldest, trend tests
  6  single mice: same-age vs different-age pairs, effect of the age gap, sex
"""
import argparse
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

BOUND = np.exp(-7)          # lower bound of alpha = 1/k_off (log k_off <= 7)


def hdr(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


def parse(group):
    parts = group.split("__")
    last = parts[-1]
    out = dict(tissue=parts[1].replace("_", " ") if len(parts) > 3 else None,
               cell_type="__".join(parts[2:-1]).replace("_", " ") if len(parts) > 3 else None)
    m = re.fullmatch(r"(\d+)m", last)
    if m:
        return dict(out, kind="pooled", age=int(m.group(1)), sex=None, mouse=None)
    m = re.fullmatch(r"(\d+)_([MF])_(.+)", last)
    if m:
        return dict(out, kind="mouse", age=int(m.group(1)), sex=m.group(2), mouse=last)
    return dict(out, kind="unknown", age=np.nan, sex=None, mouse=None)


def three_way(a, b, g):
    a, b, g = (np.asarray(x, float) for x in (a, b, g))
    mu = g * a / (a + b)
    var = mu * (1 + g * a * b ** 2 / ((a + b) * (a + b + a * b)))
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    cyc = np.maximum(g ** 2 * (a * b / (a + b) ** 2 - A * B / ((a + b) * C)), 0)
    return mu / var, cyc / var, 1 - (mu + cyc) / var


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-file", default="Tabula_Muris_Senis/analysis_TMS/TMS_gene_f2.csv.gz")
    ap.add_argument("--summary", default="Tabula_Muris_Senis/analysis_TMS/TMS_group_summary.csv")
    ap.add_argument("--pairs", default="Tabula_Muris_Senis/analysis_TMS/TMS_pair_comparisons.csv")
    ap.add_argument("--p", type=float, default=0.15, help="capture efficiency used for gamma (10x v2)")
    args = ap.parse_args()

    d = pd.read_csv(args.gene_file)
    d = d[np.isfinite(d.f2) & (d.f2 > 0) & (d.f2 < 1)].copy()
    meta = pd.DataFrame({g: parse(g) for g in d.group.unique()}).T
    meta.index.name = "group"
    d = d.join(meta, on="group")
    if "Mean_Obs" in d:
        imp = (d.Mean_Obs * (d.alpha + d.beta) / (d.gamma * d.alpha)).median()
        print(f"p implied by the table: {imp:.3f} (expected {args.p})")
    unk = meta[meta.kind == "unknown"]
    if len(unk):
        print(f"WARNING: {len(unk)} group names not recognised, e.g. {list(unk.index[:3])}")
    P = d[d.kind == "pooled"]
    print(f"{meta.kind.value_counts().to_dict()} groups; {len(P):,} gene x group rows in age-pooled groups")

    # ------------------------------------------------------------------ 1
    hdr("1. f2 in the age-pooled groups")
    g = P.groupby("group").f2
    gm = g.median()
    print(f"{len(gm)} groups; group medians {gm.min():.3f}-{gm.max():.3f}; median over groups {gm.median():.3f}")
    fr = g.apply(lambda x: (x > 0.5).mean())
    print(f"fraction of genes with f2 > 0.5 per group: median {fr.median():.1%}, range {fr.min():.1%}-{fr.max():.1%}")
    print(f"fitted genes per group: {g.size().min()}-{g.size().max()}, median {g.size().median():g}")

    # ------------------------------------------------------------------ 2
    hdr("2. Parameter regime (age-pooled groups)")
    at_bound = P.alpha <= BOUND * 1.01
    burst = P.gamma * P.alpha
    on = P.alpha / (P.alpha + P.beta)
    print(f"alpha at the lower bound (k_off at its upper bound): {at_bound.mean():.1%}")
    print(f"alpha <= 0.1: {(P.alpha <= 0.1).mean():.1%};  alpha <= 1: {(P.alpha <= 1).mean():.1%}")
    print(f"beta: median {P.beta.median():.3g} (IQR {P.beta.quantile(.25):.3g}-{P.beta.quantile(.75):.3g}); "
          f"beta < 1: {(P.beta < 1).mean():.1%}")
    print(f"burst size gamma*alpha: median {burst.median():.3g}; > 1: {(burst > 1).mean():.1%}")
    print(f"fraction of time active: median {on.median():.2%}")
    bursty = (P.alpha <= 0.1) & (burst > 1)
    print(f"bursty (alpha <= 0.1 and burst size > 1): {bursty.mean():.1%}")
    print(f"k_on = 1/beta for bursty genes: median {(1 / P.beta[bursty]).median():.3g}  "
          f"(> 1 = several bursts per mRNA lifetime)")
    for lab, m in (("at bound", at_bound), ("not at bound", ~at_bound)):
        print(f"  f2 for fits {lab}: median {P.f2[m].median():.3f} ({m.sum():,} rows)")

    # ------------------------------------------------------------------ 3
    hdr("3. Three-way split of the variance (age-pooled groups)")
    shot, cyc, sw = three_way(P.alpha, P.beta, P.gamma)
    print(f"check |f2 - recomputed| max {np.max(np.abs(sw - P.f2.to_numpy())):.1e}")
    for lab, v in (("shot noise 1/F", shot), ("regular cycle", cyc), ("random switching f2", sw)):
        q = np.percentile(v, [25, 50, 75])
        print(f"  {lab:20s} median {q[1]:.3f} (IQR {q[0]:.3f}-{q[2]:.3f})")
    print(f"  regular-cycle share < 0.05: {(cyc < 0.05).mean():.1%};  > 0.3: {(cyc > 0.3).mean():.1%}")
    print(f"  Spearman(f2, 1 - 1/F) over all rows: {stats.spearmanr(sw, 1 - shot).statistic:.3f}")

    # ------------------------------------------------------------------ 4
    hdr("4. Cell types (age-pooled groups)")
    gs = meta[meta.kind == "pooled"].copy()
    gs["median_f2"] = gm
    if os.path.exists(args.summary):
        s = pd.read_csv(args.summary).drop_duplicates("group").set_index("group")
        for c in ("family", "compartment"):
            if c in s:
                gs[c] = s[c].reindex(gs.index)
    key = "cell_type"
    ct = gs.groupby(key).median_f2.agg(["median", "size"]).sort_values("median")
    print(ct.round(3).to_string())
    print(f"range of cell-type medians: {ct['median'].min():.3f}-{ct['median'].max():.3f}")
    if "compartment" in gs:
        print(gs.groupby("compartment").median_f2.agg(["median", "size"]).round(3).to_string())

    # ------------------------------------------------------------------ 5
    hdr("5. Ageing series (age-pooled groups at >= 3 ages)")
    rows = []
    for (t, c), x in gs.groupby(["tissue", "cell_type"]):
        if x.age.nunique() < 3:
            continue
        x = x.sort_values("age")
        r = stats.spearmanr(x.age.astype(float), x.median_f2).statistic
        rows.append(dict(tissue=t, cell_type=c, ages=list(x.age.astype(int)),
                         medians=list(x.median_f2.round(3)), max_min=x.median_f2.max() - x.median_f2.min(),
                         old_young=x.median_f2.iloc[-1] - x.median_f2.iloc[0], spearman_age=r))
    S = pd.DataFrame(rows)
    if len(S):
        for r in S.itertuples():
            print(f"  {r.tissue:12s} {r.cell_type:26s} ages {r.ages} medians {r.medians}  "
                  f"max-min {r.max_min:.3f}  oldest-youngest {r.old_young:+.3f}  r_s(age) {r.spearman_age:+.2f}")
        print(f"series: {len(S)}; oldest-youngest {S.old_young.min():+.3f} to {S.old_young.max():+.3f} "
              f"(higher in {(S.old_young > 0).sum()}, lower in {(S.old_young < 0).sum()}); "
              f"max-min {S.max_min.min():.3f}-{S.max_min.max():.3f}")
        if len(S) >= 5:
            w = stats.wilcoxon(S.old_young)
            print(f"Wilcoxon test of oldest-youngest = 0 over series: p = {w.pvalue:.3g}")
        # pooled test: group median against age, within series (centred per series)
        x = gs[gs.set_index(["tissue", "cell_type"]).index.isin(list(zip(S.tissue, S.cell_type)))].copy()
        x["centred"] = x.median_f2 - x.groupby(["tissue", "cell_type"]).median_f2.transform("mean")
        r = stats.spearmanr(x.age.astype(float), x.centred)
        print(f"all series together, series-centred median f2 against age: r_s = {r.statistic:+.3f}, "
              f"p = {r.pvalue:.3g} ({len(x)} groups)")

    # ------------------------------------------------------------------ 6
    hdr("6. Single mice: same-age vs different-age pairs")
    if not os.path.exists(args.pairs):
        print(f"{args.pairs} not found: section skipped")
        return
    pr = pd.read_csv(args.pairs)
    cols = ["spearman_f2", "lin_ccc_f2", "abs_diff_P25", "abs_diff_median", "abs_diff_P75"]
    t = pr.groupby("level")[cols].median()
    t.insert(0, "n", pr.groupby("level").size())
    print(t.round(3).to_string())
    same, diff = pr[pr.level == "mouse"], pr[pr.level == "age"]
    for c in ("spearman_f2", "lin_ccc_f2", "abs_diff_median"):
        u = stats.mannwhitneyu(same[c], diff[c])
        print(f"  {c}: same age median {same[c].median():.3f}, different ages {diff[c].median():.3f}; "
              f"Mann-Whitney p = {u.pvalue:.3g}")
    if "age_gap_m" in diff:
        for c in ("spearman_f2", "abs_diff_median"):
            r = stats.spearmanr(diff.age_gap_m, diff[c])
            print(f"  different-age pairs, {c} against age gap: r_s = {r.statistic:+.3f}, p = {r.pvalue:.3g} "
                  f"(n = {len(diff)})")
    sx = lambda s: re.search(r"__\d+_([MF])_", s).group(1) if re.search(r"__\d+_([MF])_", s) else None  # noqa: E731
    pr["sex_a"], pr["sex_b"] = pr.group_a.map(sx), pr.group_b.map(sx)
    mixed = pr[(pr.level == "mouse") & (pr.sex_a != pr.sex_b)]
    print(f"\nsame-age pairs of different sex: {len(mixed)}")
    for r in mixed.itertuples():
        print(f"  {r.group_a.split('__', 1)[1]}  vs  {r.group_b.split('__')[-1]}: r_s {r.spearman_f2:.3f}, "
              f"|dP50| {r.abs_diff_median:.3f}")
    ss = pr[(pr.level == "mouse") & (pr.sex_a == pr.sex_b)]
    if len(mixed) and len(ss):
        print(f"  median r_s: mixed sex {mixed.spearman_f2.median():.3f} vs same sex {ss.spearman_f2.median():.3f}")


if __name__ == "__main__":
    main()
