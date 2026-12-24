#!/usr/bin/env python3
"""
sex_age_TS.py -- does f2 depend on donor sex or age in Tabula Sapiens?

Reads   analysis_TS/TS_group_summary.csv   (written by main_figure_TS.py)
        analysis_TS/TS_gene_f2.csv.gz
Writes  analysis_TS/TS_sex_age_pairs.csv
        analysis_TS/fig_TS_sex_age.png

Three analyses, from most to least controlled:

 1. Matched replicates. Within each (tissue, cell type) measured in >= 2 donors,
    every pair of donors of DIFFERENT sex gives  d = median f2(male) - median f2(female),
    and every pair gives  d = median f2(older) - median f2(younger) with the age gap.
    Tissue and cell type are identical within a pair, so they cannot confound.
    Tests: Wilcoxon signed-rank on the male-female differences; Spearman between
    the older-younger difference and the age gap.

 2. Gene-level version of 1: for each mixed-sex pair, the median over shared genes of
    f2(male gene) - f2(female gene).  Less noisy than comparing two medians.

 3. All 106 groups: median f2 ~ cell type + sex + age (OLS).  Sex and age are
    properties of the 13 donors, so this has little power and is confounded with
    everything else about the donors; it is reported for completeness only.

Caveat for the paper: sex and age are donor-level. With 13 donors (58 male / 48 female
groups, ages 33-74, most groups from donors aged 57-69), a null result means "no
detectable effect", not "no effect".
"""
import argparse
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, MUTED, GRID, C1, C2, C3 = "#1f1f1e", "#6b6a64", "#e4e3dd", "#2a78d6", "#eb6834", "#1baf7a"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="analysis_TS")
    a = ap.parse_args()
    S = pd.read_csv(f"{a.dir}/TS_group_summary.csv")
    Gf = pd.read_csv(f"{a.dir}/TS_gene_f2.csv.gz", usecols=["group", "Gene", "f2"])
    by_group = {g: d.set_index("Gene").f2 for g, d in Gf.groupby("group")}

    rows = []
    for (tis, ct), v in S.groupby(["tissue", "cell_type"]):
        for (_, x), (_, y) in combinations(v.iterrows(), 2):
            shared = by_group[x.group].index.intersection(by_group[y.group].index)
            if x.sex != y.sex:
                m, f = (x, y) if x.sex == "M" else (y, x)
                d_sex = m.f2_median - f.f2_median
                d_sex_gene = float(np.median(by_group[m.group][shared] - by_group[f.group][shared]))
            else:
                d_sex = d_sex_gene = np.nan
            o, yng = (x, y) if x.age >= y.age else (y, x)
            rows.append(dict(tissue=tis, cell_type=ct, donor_a=x.donor, donor_b=y.donor,
                             sex_pair="".join(sorted([x.sex, y.sex])), age_gap=o.age - yng.age,
                             d_male_minus_female=d_sex, d_male_minus_female_genes=d_sex_gene,
                             d_older_minus_younger=o.f2_median - yng.f2_median,
                             shared_genes=len(shared)))
    P = pd.DataFrame(rows)
    P.to_csv(f"{a.dir}/TS_sex_age_pairs.csv", index=False)

    mix = P.dropna(subset=["d_male_minus_female"])
    print(f"replicate pairs: {len(P)}  (mixed-sex: {len(mix)}, same-sex: {len(P) - len(mix)})")
    if len(mix) >= 5:
        w = wilcoxon(mix.d_male_minus_female)
        wg = wilcoxon(mix.d_male_minus_female_genes)
        print(f"\nSEX (male - female, same tissue & cell type):")
        print(f"  median f2 difference: median {mix.d_male_minus_female.median():+.3f}, "
              f"{(mix.d_male_minus_female > 0).sum()}/{len(mix)} pairs male higher, "
              f"Wilcoxon p = {w.pvalue:.2g}")
        print(f"  gene-level difference: median {mix.d_male_minus_female_genes.median():+.3f}, "
              f"Wilcoxon p = {wg.pvalue:.2g}")
    if len(P) >= 5:
        r = spearmanr(P.age_gap, P.d_older_minus_younger)
        print(f"\nAGE (older - younger, same tissue & cell type):")
        print(f"  median difference {P.d_older_minus_younger.median():+.3f}, "
              f"{(P.d_older_minus_younger > 0).sum()}/{len(P)} pairs older higher; "
              f"Spearman with age gap rho = {r.correlation:+.2f}, p = {r.pvalue:.2g}")

    try:
        import statsmodels.formula.api as smf
        m = smf.ols("f2_median ~ C(cell_type) + C(sex) + age", data=S).fit()
        print("\nALL GROUPS (OLS, donor-level effects, low power):")
        for k in [c for c in m.params.index if c.startswith("C(sex)") or c == "age"]:
            lo, hi = m.conf_int().loc[k]
            print(f"  {k:12s} {m.params[k]:+.4f}  95% CI [{lo:+.4f}, {hi:+.4f}]  p = {m.pvalues[k]:.2g}")
    except ImportError:
        print("\n(statsmodels not installed: skipping the all-groups regression)")

    # ---------- figure ----------
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0), layout="constrained")
    ax = axs[0]
    if len(mix):
        mix = mix.sort_values("d_male_minus_female")
        yy = np.arange(len(mix))
        ax.axvline(0, color=MUTED, lw=0.8)
        ax.plot(mix.d_male_minus_female, yy, "o", ms=5, color=C1, mec="white", mew=0.8)
        ax.set_yticks(yy, [f"{t.replace('_', ' ')}: {c} ({a}/{b})" for t, c, a, b in
                           zip(mix.tissue, mix.cell_type, mix.donor_a, mix.donor_b)],
                      fontsize=6.5)
        ax.set_xlabel("median $f_2$: male $-$ female")
        ax.set_title("Sex (mixed-sex replicate pairs)", fontsize=9, color=INK)
        ax.grid(axis="x", color=GRID, lw=0.6)
    ax = axs[1]
    ax.axhline(0, color=MUTED, lw=0.8)
    for sp, col, mk, lab in [("FM", C1, "o", "male + female"), ("FF", C2, "s", "both female"),
                             ("MM", C3, "^", "both male")]:
        s = P[P.sex_pair == sp]
        if len(s):
            ax.plot(s.age_gap, s.d_older_minus_younger, mk, ms=5,
                    color=col, mec="white", mew=0.8, label=lab, alpha=0.9)
    ax.set_xlabel("age gap between donors (years)")
    ax.set_ylabel("median $f_2$: older $-$ younger")
    ax.set_title("Age (all replicate pairs)", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=7); ax.grid(color=GRID, lw=0.6)
    fig.savefig(f"{a.dir}/fig_TS_sex_age.png", dpi=200)
    print(f"\nwrote {a.dir}/TS_sex_age_pairs.csv and {a.dir}/fig_TS_sex_age.png")


if __name__ == "__main__":
    main()
