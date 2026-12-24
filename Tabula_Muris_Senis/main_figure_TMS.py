#!/usr/bin/env python3
"""
main_figure_TMS.py -- switching-noise fraction f2 for Tabula Muris Senis (droplet, 10x 3' v2, p = 0.15).

Reads (run from the TMS scratch folder)
  estimate_TMS_age/mle_sizefactor_estimates_<group>.csv     age-pooled fits
  estimate_TMS_mouse/mle_sizefactor_estimates_<group>.csv   per-mouse fits
  selected_groups_TMS_age.csv, selected_groups_TMS_mouse.csv
  prepared_TMS_{age,mouse}/<group>/<group>_cells.csv        (optional: UMIs per cell -> depth checks)

Writes (analysis_TMS/)
  TMS_group_summary.csv         one row per group (both groupings): genes fitted/converged/at bound,
                                f2 quartiles, frac f2 > 0.5, cells, median UMIs/cell, top-10-gene UMI share,
                                Spearman(f2, mean expression) over genes
  TMS_gene_f2.csv.gz            one row per gene per group: mean, alpha, beta, gamma, f2
  TMS_ageing_series.csv         per (tissue, cell type) with >= 3 ages: median f2 per age, trend of the
                                group medians, gene-level trend (genes fitted at every age), oldest-youngest
  TMS_pair_comparisons.csv      pairs of groups differing in ONE factor:
                                  mouse     = per-mouse, same tissue, cell type and age
                                  age       = per-mouse, same tissue and cell type, different age
                                  cell type = age-pooled, same tissue and age, different cell type
                                (no tissue level: too few same-cell-type/same-age pairs across tissues)
                                with |difference| of P25, P50, P75 of f2, Spearman r_s and Lin's CCC
  TMS_sex_pairs.csv             per-mouse pairs of the same tissue, cell type and age but different sex
  TMS_young_groups.csv          the 3-month groups (for the cross-species comparison with TS)
  TMS_report.txt                the printed summary
  fig_TMS_ageing_series.png     f2 of genes per age (box) for each series
  fig_TMS_variation_levels.png  mouse vs age vs cell-type differences (percentiles; r_s and CCC)
  fig_TMS_family_medians.png    P25, median, P75 of f2 of every age-pooled group by cell-type family
  fig_TMS_overview.pdf          A densities, B family, C-D variation levels, E ageing series
                                (drawn at print size, 7.0 in wide)
  fig_TMS_f2_density.png        f2 densities by compartment (age-pooled groups)
  fig_TMS_depth.png             group median f2 against median UMIs per cell

f2 = 1 - sigma2_D / sigma2_2 in the overflow-safe form (numerator and denominator divided by
e^(alpha+beta)); alpha = 1/k_off, beta = 1/k_on, gamma = k_eff / p.

Caveat printed with the results: in TMS droplet, 1m, 24m and 30m mice are male and 21m mice female;
only 3m and 18m have both sexes, so age trends are not separable from sex except there.

"""
import argparse
import os
import re
import textwrap
from contextlib import contextmanager
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import binomtest, gaussian_kde, spearmanr, wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory

# reference palette: categorical slots 1-4 (identity), ink/muted/grid for text and axes
COMP_COLOR = {"immune": "#2a78d6", "stromal": "#eb6834", "endothelial": "#1baf7a",
              "epithelial": "#eda100"}
POOLED = "#2a78d6"                            # age-pooled boxes
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
LO, HI = np.array([-7.0, -7.0, -7.0]), np.array([7.0, 7.0, 10.0])   # log-parameter bounds of the fit
# Figure style: the same in every figure script of the manuscript (make_figures.py, make_si_figures.py,
# go_tertile_enrichment.py, main_figure_TS.py, si_figure_tex_TS.py, main_figure_TMS.py). The overview figure is drawn at its
# printed size (7.0 in wide), so these font sizes are the printed sizes: 8 pt text, 7.5 pt ticks and small
# labels, 12 pt panel letters.  Include it at natural size:
#     \makebox[\textwidth][c]{\includegraphics{fig_TMS_overview.pdf}}
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,                 # editable, searchable text in the PDF
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.cal": "sans", "mathtext.sf": "sans", "mathtext.default": "regular",
    "axes.unicode_minus": False,
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "savefig.dpi": 600})
FS_PANEL = 12

LOG = []


def say(s=""):
    print(s)
    LOG.append(s)


def sanitize(s):
    s = re.sub(r"[^0-9A-Za-z]+", "_", str(s)).strip("_")
    return s or "NA"


def group_id(r, prefix="TMS"):
    return "__".join(sanitize(p) for p in [prefix, r.tissue, r.cell_type, r.donor])


def f2_stable(a, b, g):
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    NE = ((a + b) * A * B - a * b * (np.exp(-b) * A + np.exp(-a) * B)) / C
    P = a**2 * (b + 1) + a * b * (b * g + b + 2) + b**2
    return g * (a + b) * NE / (a * P)


def load_group(path, p, drop_bound):
    d = pd.read_csv(path)
    n_fit = len(d)
    par = d[["k_on_Est", "k_off_Est", "k_eff_Est"]]
    ok = par.notna().all(axis=1) & (par > 0).all(axis=1)
    d = d[ok].copy()
    logs = np.log(d[["k_on_Est", "k_off_Est", "k_eff_Est"]].values)
    d["at_bound"] = ((np.abs(logs - LO) < 0.01) | (np.abs(logs - HI) < 0.01)).any(axis=1)
    n_bound = int(d.at_bound.sum())
    d = d[d["Converged"].astype(bool)]
    n_conv = len(d)
    if drop_bound:
        d = d[~d.at_bound]
    d["alpha"], d["beta"] = 1 / d["k_off_Est"], 1 / d["k_on_Est"]
    d["gamma"] = d["k_eff_Est"] / p
    d["f2"] = f2_stable(d.alpha.values, d.beta.values, d.gamma.values)
    bad = ~np.isfinite(d.f2) | (d.f2 <= 0) | (d.f2 >= 1)
    stats = dict(genes_fitted=n_fit, genes_valid=int(ok.sum()), genes_converged=n_conv,
                 genes_at_bound=n_bound, f2_outside_01=int(bad.sum()))
    d = d[~bad]
    stats["genes_used"] = len(d)
    return d[["Gene", "Mean_Obs", "alpha", "beta", "gamma", "f2", "at_bound"]], stats


def depth_stats(cells_csv, d):
    """median UMIs per cell and share of UMIs taken by the 10 highest-mean genes"""
    if not os.path.exists(cells_csv):
        return dict(median_umis=np.nan, top10_umi_share=np.nan)
    c = pd.read_csv(cells_csv, usecols=lambda x: x in ("n_umis",))
    if "n_umis" not in c:
        return dict(median_umis=np.nan, top10_umi_share=np.nan)
    top10 = d.Mean_Obs.nlargest(10).sum()
    return dict(median_umis=float(c.n_umis.median()), top10_umi_share=float(top10 / c.n_umis.mean()))


def kde(x, grid):
    return gaussian_kde(x)(grid) if len(x) > 2 and np.std(x) > 0 else np.zeros_like(grid)


def lin_ccc(x, y):
    """Lin's concordance correlation coefficient: 1 only if the values are identical
    (penalises reordering AND any shift or scale difference between x and y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxy = np.mean((x - x.mean()) * (y - y.mean()))
    return 2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def compare(a, b):
    """genes fitted in both groups: count, Spearman r_s (order), Lin's CCC (values),
    median over genes of f2(a) - f2(b)"""
    m = a.merge(b, on="Gene", suffixes=("_a", "_b"))
    dmed = float(np.median(m.f2_a - m.f2_b)) if len(m) else np.nan
    if len(m) < 20:
        return len(m), np.nan, np.nan, dmed
    return len(m), spearmanr(m.f2_a, m.f2_b).correlation, lin_ccc(m.f2_a, m.f2_b), dmed


def load_set(groups_csv, est_dir, prep_dir, p, drop_bound, grouping):
    G = pd.read_csv(groups_csv, dtype={"donor": str})
    G["group"] = [group_id(r) for r in G.itertuples()]
    genes, rows, missing = {}, [], []
    for r in G.itertuples():
        f = os.path.join(est_dir, f"mle_sizefactor_estimates_{r.group}.csv")
        if not os.path.exists(f):
            missing.append(r.group)
            continue
        d, st = load_group(f, p, drop_bound)
        genes[r.group] = d
        q = np.percentile(d.f2, [25, 50, 75]) if len(d) else [np.nan] * 3
        rho_mean = spearmanr(d.f2, d.Mean_Obs).correlation if len(d) >= 20 else np.nan
        dep = depth_stats(os.path.join(prep_dir, r.group, f"{r.group}_cells.csv"), d)
        rows.append({**r._asdict(), "grouping": grouping, **st, "f2_P25": q[0], "f2_median": q[1],
                     "f2_P75": q[2], "frac_f2_gt_0.5": float((d.f2 > 0.5).mean()) if len(d) else np.nan,
                     "rho_f2_vs_mean": rho_mean, **dep})
    S = pd.DataFrame(rows).drop(columns="Index")
    say(f"{grouping:6s}: estimates found for {len(S)} / {len(G)} groups"
        + (f"  MISSING: {', '.join(missing)}" if missing else ""))
    return S, genes


def ageing_series(SA, GA, SM, GM):
    """trend of f2 with age within each (tissue, cell type) of the ageing arm"""
    rows = []
    ser = SA[SA.arms.astype(str).str.contains("ageing")]
    for (tis, ct), v in ser.groupby(["tissue", "cell_type"]):
        v = v.sort_values("age_m")
        if v.age_m.nunique() < 3:
            continue
        rho_g, p_g = spearmanr(v.age_m, v.f2_median)
        slope = np.polyfit(v.age_m, v.f2_median, 1)[0] * 10          # per 10 months
        # gene level: genes fitted at every age of the series
        tabs = [GA[g].set_index("Gene").f2.rename(f"{a}m") for g, a in zip(v.group, v.age_m)]
        W = pd.concat(tabs, axis=1, join="inner")
        ages = v.age_m.values
        if len(W) >= 20:
            gr = np.array([spearmanr(ages, row).correlation for row in W.values])
            gr = gr[np.isfinite(gr)]
            n_pos, n_neg = int((gr > 0).sum()), int((gr < 0).sum())
            p_sign = binomtest(n_pos, n_pos + n_neg).pvalue if n_pos + n_neg else np.nan
            dd = W.iloc[:, -1] - W.iloc[:, 0]
            p_w = wilcoxon(dd).pvalue if (dd != 0).sum() >= 10 else np.nan
            gene_part = dict(genes_all_ages=len(W), gene_rho_median=float(np.median(gr)),
                             frac_genes_increasing=n_pos / max(n_pos + n_neg, 1), sign_test_p=p_sign,
                             oldest_minus_youngest_median=float(dd.median()), wilcoxon_p=p_w)
        else:
            gene_part = dict(genes_all_ages=len(W))
        mice = SM[(SM.tissue == tis) & (SM.cell_type == ct)] if len(SM) else SM
        rho_m = spearmanr(mice.age_m, mice.f2_median).correlation if len(mice) >= 4 else np.nan
        rows.append(dict(tissue=tis, cell_type=ct, family=v.family.iloc[0],
                         ages=",".join(f"{a}m" for a in v.age_m), n_ages=len(v),
                         **{f"median_f2_{a}m": m for a, m in zip(v.age_m, v.f2_median)},
                         group_median_rho=rho_g, group_median_p=p_g, slope_per_10m=slope,
                         depth_rho=(spearmanr(v.median_umis, v.f2_median).correlation
                                    if v.median_umis.notna().sum() >= 3 else np.nan),
                         n_mouse_groups=len(mice), mouse_median_rho=rho_m, **gene_part))
    return pd.DataFrame(rows)


def _pair_row(level, grouping, g1, g2, r1, r2, G):
    n, rho, ccc, _ = compare(G[g1], G[g2])
    return dict(level=level, grouping=grouping, group_a=g1, group_b=g2, shared_genes=n,
                spearman_f2=rho, lin_ccc_f2=ccc, abs_diff_P25=abs(r1.f2_P25 - r2.f2_P25),
                abs_diff_median=abs(r1.f2_median - r2.f2_median), abs_diff_P75=abs(r1.f2_P75 - r2.f2_P75),
                age_gap_m=abs(r1.age_m - r2.age_m))


def pair_levels(SA, GA, SM, GM):
    """pairs of groups differing in ONE factor:
         mouse     = per-mouse groups, same tissue, cell type and age
         age       = per-mouse groups, same tissue and cell type, different age
         cell type = age-pooled groups, same tissue and age, different cell type
       (same cell type in two tissues at one age is too rare in TMS to form a level)"""
    rows = []
    im = SM.set_index("group")
    for g1, g2 in combinations(im.index, 2):
        r1, r2 = im.loc[g1], im.loc[g2]
        if r1.tissue == r2.tissue and r1.cell_type == r2.cell_type:
            rows.append(_pair_row("mouse" if r1.age_m == r2.age_m else "age", "mouse", g1, g2, r1, r2, GM))
    ia = SA.set_index("group")
    for g1, g2 in combinations(ia.index, 2):
        r1, r2 = ia.loc[g1], ia.loc[g2]
        if r1.age_m == r2.age_m and r1.tissue == r2.tissue and r1.cell_type != r2.cell_type:
            rows.append(_pair_row("cell type", "age", g1, g2, r1, r2, GA))
    return pd.DataFrame(rows)


def sex_pairs(SM, GM):
    rows = []
    for (tis, ct, age), v in SM.groupby(["tissue", "cell_type", "age_m"]):
        m, f = v[v.sex == "male"], v[v.sex == "female"]
        for rm in m.itertuples():
            for rf in f.itertuples():
                n, rho, ccc, dmed = compare(GM[rm.group], GM[rf.group])
                rows.append(dict(tissue=tis, cell_type=ct, age_m=age, male=rm.donor, female=rf.donor,
                                 shared_genes=n, spearman_f2=rho, lin_ccc_f2=ccc,
                                 median_male_minus_female_genes=dmed,
                                 group_median_male_minus_female=rm.f2_median - rf.f2_median))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ drawing (shared by the single
# figures and the combined overview figure, so both always show the same thing)
#
# Text size. The overview figure is drawn at its printed size, OVERVIEW_W x OVERVIEW_H inches, so no
# scaling is needed (OVERVIEW_SCALE = 1): text prints at 8 pt, the smallest labels at 7.5 pt.
OVERVIEW_W, OVERVIEW_H, OVERVIEW_SCALE = 7.0, 7.6, 1.0
_SCALE = [1.0]


def fs(pt):
    """font size in the current figure"""
    return pt * _SCALE[0]


def mk(x):
    """marker size / line width in the current figure (grows a little less than text)"""
    return x * (1 + 0.6 * (_SCALE[0] - 1))


@contextmanager
def scaled(k):
    """draw (and save) a figure with all text scaled by k"""
    old, _SCALE[0] = _SCALE[0], k
    try:
        with plt.rc_context({"font.size": 8 * k, "axes.linewidth": mk(0.6),
                             "xtick.major.width": mk(0.6), "ytick.major.width": mk(0.6),
                             "xtick.major.size": mk(2.5), "ytick.major.size": mk(2.5),
                             "legend.handlelength": 1.0, "legend.columnspacing": 1.0,
                             "legend.handletextpad": 0.4}):
            yield
    finally:
        _SCALE[0] = old


def wrap(s, width):
    return "\n".join(textwrap.wrap(str(s), width, break_long_words=False)) or str(s)


def letter(ax, sf, lab):
    """panel letter at the top of subfigure sf, left of axes ax"""
    ax.text(-0.32, 1.0, lab, fontsize=fs(12), fontweight="bold", color=INK, va="top", ha="left",
            transform=blended_transform_factory(ax.transAxes, sf.transSubfigure))


QUART = [("P25", "#86b6ef"), ("P50", "#2a78d6"), ("P75", "#104281")]     # one-hue ordinal ramp


def box_kw():
    return dict(showfliers=False, whiskerprops=dict(color=MUTED, lw=mk(1)), capprops=dict(color=MUTED, lw=mk(1)),
                medianprops=dict(color="white", lw=mk(1.6)))


LEVELS = ["mouse", "age", "cell type"]
# x tick labels of panels C and D: each pair of groups differs in only this one factor
LEVEL_LAB = {"mouse": "between\nmice", "age": "between\nages", "cell type": "between\ncell types"}


AGE_LABEL_PRIORITY = [3, 18, 24, 30, 1, 21, 12]       # (no longer used)
AGES_ALL = [1, 3, 18, 21, 24, 30]                    # ages of the seven ageing series


def draw_series_panel(ax, r, SA, GA, small=False):
    v = SA[(SA.tissue == r.tissue) & (SA.cell_type == r.cell_type)].sort_values("age_m")
    data = [GA[g].f2.values for g in v.group]
    # categorical age axis shared by all panels, so that every age has its own labelled tick (item 21)
    pos = [AGES_ALL.index(a) for a in v.age_m.values]
    bp = ax.boxplot(data, positions=pos, widths=0.62, showfliers=False, patch_artist=True,
                    medianprops=dict(color=INK, lw=mk(1.1)), whiskerprops=dict(color=MUTED, lw=mk(0.7)),
                    capprops=dict(color=MUTED, lw=mk(0.7)), boxprops=dict(color=POOLED, lw=mk(0.7)))
    for b in bp["boxes"]:
        b.set_facecolor("#cde2fb")
    ax.set_title(wrap(f"{r.tissue.replace('_', ' ')}: {r.cell_type}", 15 if small else 26),
                 fontsize=fs(7.5 if small else 8), color=INK, linespacing=1.0)
    # a tick at every age, but a number only where it has room: ages closer than 5 months (1/3, 18/21/24)
    # would run together, so the more informative one is labelled (3 = young reference, then 18, 24, 30)
    ax.set_xticks(range(len(AGES_ALL)), [str(a) for a in AGES_ALL], fontsize=fs(7.5))
    ax.set_xlim(-0.6, len(AGES_ALL) - 0.4); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_xlabel("age (months)", fontsize=fs(8), labelpad=1)


def series_handles():
    return [plt.Rectangle((0, 0), 1, 1, fc="#cde2fb", ec=POOLED, label="genes, mice of one age pooled")]


def draw_density(axs, SA, GA, comps, grid):
    for ax, comp in zip(axs, comps):
        sub = SA[SA.compartment == comp]
        for g in sub.group:
            ax.plot(grid, kde(GA[g].f2.values, grid), color=COMP_COLOR[comp], lw=mk(0.7), alpha=0.5)
        ax.set_title(f"{comp}\n({len(sub)} group{'s' if len(sub) != 1 else ''})", color=INK, fontsize=fs(8))
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"]); ax.set_xlabel("$f_2$")
        ax.grid(axis="y", color=GRID, lw=mk(0.6))
    axs[0].set_ylabel("density")


def family_rows(SA):
    return np.where(SA.family == "tissue-specific", SA.cell_type, SA.family)


FAMILY_GAP = 1.6       # empty slots between two families in the family panel


def family_slots(SA):
    """number of y slots the family panel uses (one per group plus the gaps between families)"""
    return len(SA) + FAMILY_GAP * (len(set(family_rows(SA))) - 1)


def draw_family(ax, SA, comps, labels=True):
    """one line per group (P25-P75, median), families stacked from lowest to highest median f2"""
    S = SA.copy()
    S["row"] = family_rows(S)
    order = S.groupby("row").f2_median.median().sort_values().index
    y0, ticks = 0.0, []
    for n, fam in enumerate(order):
        sub = S[S.row == fam].sort_values("age_m", ascending=False)
        ys = y0 + np.arange(len(sub))
        ticks.append(ys.mean())
        for r, y in zip(sub.itertuples(), ys):
            col = COMP_COLOR.get(r.compartment, MUTED)
            ax.plot([r.f2_P25, r.f2_P75], [y] * 2, color=col, lw=mk(0.7), alpha=0.5)
            ax.plot([r.f2_P25, r.f2_P75], [y] * 2, "o", ms=mk(3), mfc="white", mec=col, mew=mk(0.7), ls="none")
            ax.plot(r.f2_median, y, "o", ms=mk(3.6), color=col, mec="white", mew=mk(0.4))
            if labels:
                ax.text(1.06, y, f"{r.age_m}m {r.tissue.replace('_', ' ')}", va="center", ha="left",
                        fontsize=fs(7.5), color=MUTED, clip_on=False)
        if n < len(order) - 1:                                  # faint rule between families
            ax.axhline(ys[-1] + (FAMILY_GAP + 1) / 2, color=GRID, lw=mk(0.6), zorder=0)
        y0 = ys[-1] + 1 + FAMILY_GAP
    ax.set_yticks(ticks, [wrap(o, 14) for o in order], fontsize=fs(7.5), linespacing=1.0)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.8, y0 - FAMILY_GAP - 0.2)
    ax.set_xlim(0, 1.04); ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_xlabel("$f_2$ of the genes\nin each group")
    for x in (0.5, 1):
        ax.axvline(x, color=GRID, lw=mk(0.6), zorder=0)
    for comp in comps:
        ax.plot([], [], "o", ms=mk(4.5), color=COMP_COLOR[comp], label=comp)
    ax.plot([], [], "o", ms=mk(4), mfc="white", mec=MUTED, mew=mk(0.8), label="P25 / P75")
    ax.plot([], [], "o", ms=mk(4.5), color=MUTED, mec="white", label="median (P50)")
    return len(order)


def _level_ticks(ax, C, levels, size=7.5):
    lab = [LEVEL_LAB[l] + f"\n(n={(C.level == l).sum()})" for l in levels]
    ax.set_xticks(range(1, len(levels) + 1), lab, fontsize=fs(size), linespacing=1.05)


def draw_var_percentiles(ax, C):
    levels = [l for l in LEVELS if l in set(C.level)]
    cols = {"P25": "abs_diff_P25", "P50": "abs_diff_median", "P75": "abs_diff_P75"}
    for k, (q, colr) in enumerate(QUART):
        data = [C.loc[C.level == l, cols[q]].dropna().values for l in levels]
        pos = np.arange(1, len(levels) + 1) + (k - 1) * 0.26
        bp = ax.boxplot(data, positions=pos, widths=0.2, patch_artist=True, **box_kw())
        for b in bp["boxes"]:
            b.set_facecolor(colr); b.set_edgecolor(colr); b.set_alpha(0.85)
        for i, dat in enumerate(data):
            ax.plot(np.random.default_rng(10 * k + i).uniform(-0.06, 0.06, len(dat)) + pos[i], dat, "o",
                    ms=mk(1.8), color=INK, alpha=0.35, mec="none")
            if len(dat):                 # median over pairs, printed on top (P25, P50, P75 on three lines)
                ax.annotate(f"{np.median(dat):.3f}", xy=(pos[i], 1.0), xycoords=ax.get_xaxis_transform(),
                            xytext=(0, -1 - 8.6 * k), textcoords="offset points", ha="center", va="top",
                            fontsize=fs(7.5), color=INK)
        ax.plot([], [], "s", ms=mk(6), color=colr, label=q)
    ymax = max((C[c].max() for c in cols.values()), default=0)
    ax.set_ylim(0, ymax * 1.75 if ymax > 0 else 1)
    _level_ticks(ax, C, levels)
    ax.set_xlim(0.5, len(levels) + 0.5)
    ax.set_ylabel("|difference in $f_2$ percentile|"); ax.grid(axis="y", color=GRID, lw=mk(0.6))
    ax.legend(frameon=False, fontsize=fs(8), ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              title="percentile of $f_2$\n(numbers: median over pairs)", title_fontsize=fs(8))


def draw_var_agreement(ax, C):
    levels = [l for l in LEVELS if l in set(C.level)]
    for k, (col, colr, lab) in enumerate([("spearman_f2", "#2a78d6", "Spearman $r_s$"),
                                           ("lin_ccc_f2", "#eb6834", "Lin's CCC")]):
        data = [C.loc[C.level == l, col].dropna().values for l in levels]
        pos = np.arange(1, len(levels) + 1) + (k - 0.5) * 0.34
        bp = ax.boxplot(data, positions=pos, widths=0.28, patch_artist=True, **box_kw())
        for b in bp["boxes"]:
            b.set_facecolor(colr); b.set_edgecolor(colr); b.set_alpha(0.85)
        for i, dat in enumerate(data):
            ax.plot(np.random.default_rng(20 * k + i).uniform(-0.07, 0.07, len(dat)) + pos[i], dat, "o",
                    ms=mk(1.8), color=INK, alpha=0.35, mec="none")
        ax.plot([], [], "s", ms=mk(6), color=colr, label=lab)
    _level_ticks(ax, C, levels)
    ax.set_ylabel("gene-level agreement"); ax.grid(axis="y", color=GRID, lw=mk(0.6))
    ax.legend(frameon=False, fontsize=fs(8), ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              title="$r_s$: same order of genes\nCCC: same values", title_fontsize=fs(8))


def draw_depth(ax, S):
    S = S[S.median_umis.notna()]
    for comp, col in COMP_COLOR.items():
        for grp, mkr in [("age", "o"), ("mouse", "^")]:
            v = S[(S.compartment == comp) & (S.grouping == grp)]
            ax.plot(v.median_umis, v.f2_median, mkr, ms=mk(5), color=col, mec="white", mew=mk(0.6),
                    alpha=0.85, ls="none")
    for comp in [c for c in COMP_COLOR if c in set(S.compartment)]:
        ax.plot([], [], "o", color=COMP_COLOR[comp], label=comp)
    ax.plot([], [], "^", color=MUTED, label="single mouse")
    ax.set_xscale("log"); ax.set_xlabel("median UMIs per cell (group)"); ax.set_ylabel("median $f_2$")
    rs = spearmanr(S.median_umis, S.f2_median).correlation if len(S) > 2 else np.nan
    ax.set_title(f"Spearman $r_s$ = {rs:.2f} ({len(S)} groups)", fontsize=fs(8), color=INK)
    ax.grid(color=GRID, lw=mk(0.6)); ax.legend(frameon=False, fontsize=fs(7))


# ------------------------------------------------------------------ figures
def make_figures(AS, S, SA, GA, SM, C, out):
    grid = np.linspace(0, 1, 301)
    comps = [c for c in COMP_COLOR if c in set(SA.compartment)]

    if len(AS):                                                   # ageing series
        nc = min(4, len(AS)); nr = int(np.ceil(len(AS) / nc))
        fig, axs = plt.subplots(nr, nc, figsize=(3.1 * nc, 2.6 * nr), layout="constrained", squeeze=False)
        for ax, r in zip(axs.flat, AS.itertuples()):
            draw_series_panel(ax, r, SA, GA)
        for ax in list(axs.flat)[len(AS):]:
            ax.axis("off")
        fig.legend(handles=series_handles(), loc="outside upper center", ncol=1, frameon=False, fontsize=8)
        fig.supylabel("$f_2$", fontsize=9)
        #fig.savefig(f"{out}/fig_TMS_ageing_series.png"); plt.close(fig)

    if len(C):                                                    # variation levels
        fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.3), layout="constrained",
                                gridspec_kw=dict(width_ratios=[1.5, 1.1]))
        draw_var_percentiles(axs[0], C); draw_var_agreement(axs[1], C)
        #fig.savefig(f"{out}/fig_TMS_variation_levels.png"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 0.16 * family_slots(SA) + 1.5), layout="constrained")   # family
    draw_family(ax, SA, comps)
    fig.legend(frameon=False, loc="outside lower center", ncol=len(comps) + 2, fontsize=8)
    #fig.savefig(f"{out}/fig_TMS_family_medians.png"); plt.close(fig)

    fig, axs = plt.subplots(1, len(comps), figsize=(3.0 * len(comps), 2.6), sharey=True,
                            layout="constrained")                  # densities
    draw_density(np.atleast_1d(axs), SA, GA, comps, grid)
    #fig.savefig(f"{out}/fig_TMS_f2_density.png"); plt.close(fig)

    if S.median_umis.notna().any():                               # depth
        fig, ax = plt.subplots(figsize=(4.6, 3.2), layout="constrained")
        draw_depth(ax, S)
        #fig.savefig(f"{out}/fig_TMS_depth.png"); plt.close(fig)

    # ---- overview: A densities, B family, C-D variation levels, E ageing series ----
    # drawn at its printed size (OVERVIEW_W x OVERVIEW_H inches); saved as PDF only
    with scaled(OVERVIEW_SCALE):
        fig = plt.figure(figsize=(OVERVIEW_W, OVERVIEW_H), layout="constrained")
        fig.get_layout_engine().set(w_pad=0.02, h_pad=0.02, hspace=0.0, wspace=0.0)
        left, right = fig.subfigures(1, 2, width_ratios=[1.9, 1], wspace=0.0)
        top, mid, bot = left.subfigures(3, 1, height_ratios=[1.3, 2.0, 3.0], hspace=0.0)
        axA = np.atleast_1d(top.subplots(1, len(comps), sharey=True))
        draw_density(axA, SA, GA, comps, grid)
        axB = right.subplots()
        axB.set_title(" ", fontsize=FS_PANEL, pad=2)            # room for the panel letter above the labels
        draw_family(axB, SA, comps, labels=True)
        right.legend(frameon=False, loc="outside lower center", ncol=2, fontsize=fs(8), handletextpad=0.2,
                     columnspacing=0.8)
        axC = axD = axE = None
        if len(C):
            axC, axD = mid.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.15, 1.0]))
            draw_var_percentiles(axC, C); draw_var_agreement(axD, C)
        if len(AS):
            nc = min(4, len(AS)); nr = int(np.ceil(len(AS) / nc))
            axs = bot.subplots(nr, nc, sharey=True, squeeze=False, gridspec_kw=dict(wspace=0.12))
            for ax, r in zip(axs.flat, AS.itertuples()):
                draw_series_panel(ax, r, SA, GA, small=True)
            for ax in list(axs.flat)[len(AS):]:
                ax.axis("off")
            for ax in axs[:, 0]:
                ax.set_ylabel("$f_2$")
            axE = axs[0, 0]
            # legend in the empty slot of the last row when there is one, else under the panels
            spare = list(axs.flat)[len(AS):]
            if spare:
                leg = spare[0].legend(handles=series_handles(), loc="center", frameon=False, fontsize=fs(8))
                leg.set_in_layout(False)
            else:
                bot.legend(handles=series_handles(), loc="outside lower center", ncol=1, frameon=False,
                           fontsize=fs(8))
        # panel letters: at the top of each row (subfigure); C/D/A/E at the left of the row or panel
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        inv = fig.transFigure.inverted()
        for ax, sf, lab in [(axA[0], top, "A"), (axB, right, "B"), (axC, mid, "C"), (axD, mid, "D"),
                            (axE, bot, "E")]:
            if ax is None:
                continue
            x0 = inv.transform((sf.bbox.x0 if lab in "ACE" else ax.get_tightbbox(rend).x0, 0))[0]
            y1 = inv.transform((0, sf.bbox.y1))[1]
            fig.text(x0, y1, lab, fontsize=FS_PANEL, fontweight="bold", color=INK, va="top", ha="left",
                     in_layout=False)
        fig.savefig(f"{out}/fig_TMS_overview.pdf")
        plt.close(fig)
        say(f"overview figure -> {out}/fig_TMS_overview.pdf  ({OVERVIEW_W:.1f} x {OVERVIEW_H:.1f} in)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=float, default=0.15, help="capture efficiency (10x 3' v2)")
    ap.add_argument("--drop-bound", action="store_true", help="exclude genes at a parameter bound")
    ap.add_argument("--outdir", default="analysis_TMS")
    a = ap.parse_args()
    out = a.outdir
    os.makedirs(out, exist_ok=True)

    say(f"Tabula Muris Senis, p = {a.p}" + ("  (genes at a bound dropped)" if a.drop_bound else ""))
    SA, GA = load_set("selected_groups_TMS_age.csv", "estimate_TMS_age", "prepared_TMS_age",
                      a.p, a.drop_bound, "age")
    SM, GM = load_set("selected_groups_TMS_mouse.csv", "estimate_TMS_mouse", "prepared_TMS_mouse",
                      a.p, a.drop_bound, "mouse")
    if SA.empty:
        return
    S = pd.concat([SA, SM], ignore_index=True)
    S.to_csv(f"{out}/TMS_group_summary.csv", index=False)
    long = pd.concat([d.assign(group=g, grouping="age") for g, d in GA.items()] +
                     [d.assign(group=g, grouping="mouse") for g, d in GM.items()])
    long.to_csv(f"{out}/TMS_gene_f2.csv.gz", index=False)

    say(f"\nfits: {S.genes_converged.sum()} of {S.genes_fitted.sum()} genes converged "
        f"({100 * S.genes_converged.sum() / S.genes_fitted.sum():.1f}%); at a bound "
        f"{S.genes_at_bound.sum()}; f2 outside (0,1) {S.f2_outside_01.sum()}")
    say(f"genes fitted per group: median {S.genes_fitted.median():.0f} "
        f"(range {S.genes_fitted.min()}-{S.genes_fitted.max()})")
    if S.median_umis.notna().any():
        say(f"median UMIs per cell: median over groups {S.median_umis.median():.0f} "
            f"(range {S.median_umis.min():.0f}-{S.median_umis.max():.0f}); "
            f"top-10-gene UMI share median {S.top10_umi_share.median():.3f}")
    say(f"group median f2 (age-pooled): median {SA.f2_median.median():.3f}, "
        f"range {SA.f2_median.min():.3f}-{SA.f2_median.max():.3f}")
    say(f"Spearman r_s(f2, mean expression) within groups: median {S.rho_f2_vs_mean.median():+.2f}")

    say("\nage-pooled groups, lowest to highest median f2:")
    say(SA.sort_values("f2_median")[["tissue", "cell_type", "donor", "n_cells", "genes_used",
                                     "f2_median", "median_umis"]].to_string(index=False))

    # ageing
    AS = ageing_series(SA, GA, SM, GM)
    AS.to_csv(f"{out}/TMS_ageing_series.csv", index=False)
    if len(AS):
        say("\nAGEING (series with >= 3 ages). group_median_rho: Spearman r_s of group medians vs age;"
            "\ngene_rho_median: median over genes fitted at every age of Spearman r_s(age, f2);"
            "\nold-young: median over genes of f2(oldest) - f2(youngest), Wilcoxon p")
        cols = ["tissue", "cell_type", "ages", "group_median_rho", "slope_per_10m", "genes_all_ages",
                "gene_rho_median", "frac_genes_increasing", "sign_test_p",
                "oldest_minus_youngest_median", "wilcoxon_p", "depth_rho", "mouse_median_rho"]
        say(AS[[c for c in cols if c in AS]].round(4).to_string(index=False))
        say("caveat: 1m/24m/30m mice are male, 21m female; only 3m and 18m mix sexes.")

    # variation levels
    C = pair_levels(SA, GA, SM, GM)
    C.to_csv(f"{out}/TMS_pair_comparisons.csv", index=False)
    if len(C):
        say("\nVARIATION LEVELS (median over pairs): |difference| in each percentile of f2;"
            "\ngene-level Spearman r_s and Lin's CCC over the genes fitted in both groups")
        say("level       pairs   |dP25|   |dP50|   |dP75|     r_s   Lin CCC")
        for lv in LEVELS:
            c = C[C.level == lv]
            if len(c):
                say(f"{lv:10s} {len(c):6d}  {c.abs_diff_P25.median():7.3f}  {c.abs_diff_median.median():7.3f}  "
                    f"{c.abs_diff_P75.median():7.3f}  {c.spearman_f2.median():6.2f}  {c.lin_ccc_f2.median():8.2f}")

    # sex
    X = sex_pairs(SM, GM)
    X.to_csv(f"{out}/TMS_sex_pairs.csv", index=False)
    if len(X):
        say(f"\nSEX (same tissue, cell type and age; {len(X)} male-female mouse pairs):")
        say(X.round(3).to_string(index=False))
        if len(X) >= 6:
            say(f"  Wilcoxon on gene-level male-female medians: p = "
                f"{wilcoxon(X.median_male_minus_female_genes).pvalue:.3g}")

    # young adults
    Y = SA[SA.arms.astype(str).str.contains("young")]
    Y[["tissue", "cell_type", "family", "compartment", "n_cells", "sex", "n_mice", "genes_used",
       "f2_P25", "f2_median", "f2_P75", "median_umis"]].to_csv(f"{out}/TMS_young_groups.csv", index=False)

    make_figures(AS, S, SA, GA, SM, C, out)
    with open(f"{out}/TMS_report.txt", "w") as fh:
        fh.write("\n".join(LOG) + "\n")
    say(f"\nwrote tables, figures and TMS_report.txt to {out}/")


if __name__ == "__main__":
    main()
