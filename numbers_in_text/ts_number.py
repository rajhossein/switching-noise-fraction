#!/usr/bin/env python3
"""
ts_number.py -- prints every Tabula Sapiens number the draft still needs (placeholders 1-4).

Run from the repository root:
    python numbers_in_text/ts_number.py
    python numbers_in_text/ts_number.py --gene-file other/TS_gene_f2.csv.gz --go-dir other/GO_tertiles

Needs: the gene-level table (group, Gene, alpha, beta, gamma, f2; Mean_Obs optional) and, for section 4,
the GO tertile table written by go_tertile_enrichment.py (TS_GO_tertile_genes.csv.gz).
Group names are assumed to contain tissue, cell type and donor as  <x>__<tissue>__<cell type>__<donor>.
Donor sex and age are those of S1 Table.
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

DONORS = {"TSP1": ("F", 59), "TSP2": ("F", 61), "TSP3": ("F", 57), "TSP4": ("F", 38), "TSP5": ("F", 40),
          "TSP6": ("M", 67), "TSP7": ("F", 69), "TSP8": ("M", 56), "TSP9": ("M", 37), "TSP10": ("M", 33),
          "TSP12": ("M", 74), "TSP14": ("M", 59), "TSP15": ("M", 46)}


def h(x):
    """1/x - 1/(e^x - 1) without cancellation."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    s = x < 1e-4
    out[s] = 0.5 - x[s] / 12 + x[s] ** 3 / 720
    xl = x[~s]
    em = np.expm1(np.minimum(xl, 700.0))
    out[~s] = np.where(xl > 700, 1 / xl, (em - xl) / (xl * em))
    return out


def f2_max(a, b):
    """lim gamma->inf of f2 (Eq 13), stable form."""
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    return (a + b) * (h(a) + h(b)) * A * B / (C * a * b)


def parse(group):
    parts = group.split("__")
    donor = next((p for p in parts if re.fullmatch(r"TSP\d+", p)), None)
    if donor is None or len(parts) < 4:
        return None
    i = parts.index(donor)
    return dict(tissue=parts[i - 2].replace("_", " "), cell_type=parts[i - 1].replace("_", " "), donor=donor)


def hdr(t):
    print("\n" + "=" * 78 + f"\n{t}\n" + "=" * 78)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-file", default="Tabula_Sapiens/analysis_TS/TS_gene_f2.csv.gz")
    ap.add_argument("--go-dir", default="Tabula_Sapiens/analysis_TS/GO_tertiles")
    ap.add_argument("--summary", default="Tabula_Sapiens/analysis_TS/TS_group_summary.csv",
                    help="optional: used for cell-type families in section 1")
    args = ap.parse_args()

    d = pd.read_csv(args.gene_file)
    d = d[np.isfinite(d["f2"]) & (d["f2"] > 0) & (d["f2"] < 1)].copy()
    meta = {g: parse(g) for g in d["group"].unique()}
    bad = [g for g, m in meta.items() if m is None]
    if bad:
        sys.exit(f"cannot parse donor from group names such as {bad[:3]}")
    m = pd.DataFrame.from_dict(meta, orient="index")
    m["sex"] = m["donor"].map(lambda x: DONORS[x][0])
    m["age"] = m["donor"].map(lambda x: DONORS[x][1])
    print(f"{len(m)} groups, {len(d):,} gene x group rows (expected 106 groups)")

    g = d.groupby("group")["f2"]
    gs = pd.DataFrame({"n_genes": g.size(), "P25": g.quantile(.25), "P50": g.median(), "P75": g.quantile(.75),
                       "frac_gt_05": g.apply(lambda x: (x > 0.5).mean())}).join(m)
    gs.index.name = "group"

    # ------------------------------------------------------------------ 1
    hdr("1. Distribution of f2 and where genes sit in parameter space")
    print(f"group medians: range {gs.P50.min():.3f}-{gs.P50.max():.3f}, median over groups {gs.P50.median():.3f}")
    print(f"fraction of genes with f2 > 0.5 per group: median {gs.frac_gt_05.median():.1%}, "
          f"range {gs.frac_gt_05.min():.1%}-{gs.frac_gt_05.max():.1%}")
    print(f"all genes pooled: {(d.f2 > 0.5).mean():.1%} have f2 > 0.5")
    for c in ("alpha", "beta", "gamma"):
        q = d[c].quantile([.25, .5, .75])
        print(f"  {c:5s} median {q[.5]:.3g}  (IQR {q[.25]:.3g}-{q[.75]:.3g})")
    ga = d["gamma"] * d["alpha"]
    print(f"  gamma*alpha (transcripts per active period) median {ga.median():.3g}; "
          f"fraction > 1: {(ga > 1).mean():.1%}")
    print(f"  fraction with alpha <= 1: {(d.alpha <= 1).mean():.1%};  beta <= 1: {(d.beta <= 1).mean():.1%};  "
          f"beta <= 3: {(d.beta <= 3).mean():.1%}")
    d["ratio"] = d["f2"] / f2_max(d["alpha"].to_numpy(), d["beta"].to_numpy())
    r = d["ratio"]
    print(f"f2 / f2max: median {r.median():.3f}; fraction > 0.9: {(r > 0.9).mean():.1%}; > 0.95: {(r > 0.95).mean():.1%}")
    gr = d.groupby("group")["ratio"].apply(lambda x: (x > 0.9).mean())
    print(f"  per group, fraction with f2/f2max > 0.9: median {gr.median():.1%}, range {gr.min():.1%}-{gr.max():.1%}")

    fam_col = None
    if os.path.exists(args.summary):
        s = pd.read_csv(args.summary)
        if "family" in s.columns:
            gs = gs.join(s.drop_duplicates("group").set_index("group")["family"])
            fam_col = "family"
    key = fam_col or "cell_type"
    fam = gs.groupby(key)["P50"].agg(["median", "size"]).sort_values("median")
    print(f"\nmedian of group-median f2 by {key} (lowest and highest 5):")
    print((fam if len(fam) <= 10 else pd.concat([fam.head(5), fam.tail(5)])).round(3).to_string())
    print(f"difference between highest and lowest {key}: {fam['median'].max() - fam['median'].min():.3f}")
    iqr = (gs.P75 - gs.P25).rename("IQR")
    sd_iqr = gs.assign(IQR=iqr).groupby(key)["IQR"].agg(["std", "size"])
    print(f"\nspread of the IQR between groups of the same {key} (families with >= 3 groups, largest first):")
    print(sd_iqr[sd_iqr["size"] >= 3].sort_values("std", ascending=False).round(3).to_string())

    # ------------------------------------------------------------------ 2
    hdr("2. Sex and age (replicate pairs: same tissue and cell type, different donor)")
    pairs = []
    for (_t, _c), grp in gs.reset_index().groupby(["tissue", "cell_type"]):
        rows = grp.to_dict("records")
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                pairs.append((rows[i], rows[j]))
    print(f"donor pairs: {len(pairs)} (expected 29)")
    f2_by_group = {k: v.set_index("Gene")["f2"] for k, v in d.groupby("group")}
    sex_d, sex_gene, age_rows = [], [], []
    for a, b in pairs:
        if a["sex"] != b["sex"]:
            mm, ff = (a, b) if a["sex"] == "M" else (b, a)
            sex_d.append(mm["P50"] - ff["P50"])
            x, y = f2_by_group[mm["group"]], f2_by_group[ff["group"]]
            sh = x.index.intersection(y.index)
            sex_gene.append(float(np.median(x[sh] - y[sh])))
        old, young = (a, b) if a["age"] >= b["age"] else (b, a)
        age_rows.append((old["age"] - young["age"], old["P50"] - young["P50"], a["sex"] + b["sex"]))
    sex_d, sex_gene = np.array(sex_d), np.array(sex_gene)
    print(f"mixed-sex pairs: {len(sex_d)} (expected 19)")
    w = stats.wilcoxon(sex_d)
    print(f"  male - female, difference in median f2: median {np.median(sex_d):+.4f}, range "
          f"{sex_d.min():+.3f} to {sex_d.max():+.3f}; male higher in {(sex_d > 0).sum()} of {len(sex_d)}; "
          f"Wilcoxon p = {w.pvalue:.3g}")
    w2 = stats.wilcoxon(sex_gene)
    print(f"  male - female, median of gene-wise differences: median {np.median(sex_gene):+.4f}; "
          f"Wilcoxon p = {w2.pvalue:.3g}")
    age = pd.DataFrame(age_rows, columns=["gap", "diff", "sexes"])
    sp = stats.spearmanr(age["gap"], age["diff"])
    print(f"  older - younger vs age gap (n={len(age)}, gap {age.gap.min()}-{age.gap.max()} y): "
          f"Spearman r_s = {sp.statistic:.3f}, p = {sp.pvalue:.3g}")
    print(f"  pairs with both donors aged 57-69: "
          f"{sum(1 for a, b in pairs if 57 <= a['age'] <= 69 and 57 <= b['age'] <= 69)}")
    print(f"  groups from TSP14: {(gs.donor == 'TSP14').sum()}")
    try:
        import statsmodels.formula.api as smf
        fit = smf.ols("P50 ~ C(cell_type) + C(sex, Treatment('F')) + age", data=gs).fit()
        ci = fit.conf_int()
        for k in fit.params.index:
            if "sex" in k or k == "age":
                lab = "sex (male - female)" if "sex" in k else "age (per year)"
                print(f"  OLS group-median f2 ~ cell type + sex + age: {lab} = {fit.params[k]:+.4f} "
                      f"(95% CI {ci.loc[k, 0]:+.4f} to {ci.loc[k, 1]:+.4f}), p = {fit.pvalues[k]:.3g}")
        print(f"  (n = {int(fit.nobs)} groups, {gs.cell_type.nunique()} cell types, R^2 = {fit.rsquared:.2f})")
        fit10 = smf.ols("P50 ~ C(cell_type) + C(sex, Treatment('F')) + I(age / 10)", data=gs).fit()
        k = "I(age / 10)"
        print(f"  same, age per decade: {fit10.params[k]:+.4f} "
              f"(95% CI {fit10.conf_int().loc[k, 0]:+.4f} to {fit10.conf_int().loc[k, 1]:+.4f})")
    except ImportError:
        print("  statsmodels not installed: regression skipped")

    # ------------------------------------------------------------------ 3
    hdr("3. Groups used for the GO analysis (>= 800 fitted genes)")
    big = gs[gs.n_genes >= 800]
    print(f"{len(big)} groups; fitted genes {big.n_genes.min()}-{big.n_genes.max()}, median {big.n_genes.median():g}")
    info = os.path.join(args.go_dir, "TS_GO_group_info.csv")
    if os.path.exists(info):
        gi = pd.read_csv(info)
        gi = gi[gi["genes_fitted"] >= 800]
        print(f"from TS_GO_group_info.csv: {len(gi)} groups; genes_fitted {gi.genes_fitted.min()}-"
              f"{gi.genes_fitted.max()}, median {gi.genes_fitted.median():g}; "
              f"genes_annotated median {gi.genes_annotated.median():g}")

    # ------------------------------------------------------------------ 4
    hdr("4. Low / mid / high f2 tertiles in the GO groups: expression and switching timescales")
    tf = os.path.join(args.go_dir, "TS_GO_tertile_genes.csv.gz")
    if not os.path.exists(tf):
        print(f"{tf} not found: section skipped")
        return
    t = pd.read_csv(tf).merge(d[["group", "Gene", "alpha", "beta", "gamma"]], on=["group", "Gene"], how="left")
    t["gamma_alpha"] = t["gamma"] * t["alpha"]
    t["frac_on"] = t["alpha"] / (t["alpha"] + t["beta"])
    cols = ["Mean_Obs", "alpha", "beta", "gamma", "gamma_alpha", "frac_on"]
    per = t.groupby(["group", "tertile"])[cols].median()
    out = per.groupby("tertile").median().reindex(["low", "mid", "high"])
    print("median over groups of the within-group median, by tertile:")
    print(out.round(3).to_string())
    for c in ("Mean_Obs", "beta", "frac_on"):
        x = per[c].unstack()
        print(f"  {c}: low > high in {(x['low'] > x['high']).sum()} of {len(x)} groups")
    rho = t.groupby("group").apply(lambda x: stats.spearmanr(x["f2"], x["Mean_Obs"]).statistic)
    print(f"within-group Spearman(f2, mean count): median {rho.median():.3f}, range {rho.min():.3f} to {rho.max():.3f}")


if __name__ == "__main__":
    main()
