#!/usr/bin/env python3
"""
main_figure_TMC.py -- switching-noise fraction f2 for Tabula Microcebus (mouse lemur, 10x 3' v2, p = 0.15);
main-text figure and tables, in the same layout as make_main_TMS.py.

Reads (run from the TMC scratch folder)
  estimate_TMC/mle_sizefactor_estimates_<group>.csv    fits, one group = tissue x cell type x individual
  selected_groups_TMC.csv                               tissue, cell_type, donor, family, compartment, age, sex
  prepared_TMC/<group>/<group>_cells.csv                (optional) UMIs per cell, contamination flag
  prepared_TMC/<group>/<group>_genes.csv                (optional) gene symbols -> cross-species matching

Writes (analysis_TMC/)
  TMC_group_summary.csv          one row per group: genes fitted/converged/at bound, f2 quartiles,
                                 frac f2 > 0.5, cells, median UMIs/cell, top-10-gene UMI share,
                                 Spearman(f2, mean expression), fraction of possibly-contaminated barcodes
  TMC_gene_f2.csv.gz             one row per gene per group: gene id, symbol, mean, alpha, beta, gamma, f2
  TMC_pair_comparisons.csv       pairs of groups differing in ONE factor:
                                   donor     = same tissue and cell type, different individual
                                   tissue    = same cell type and individual, different tissue
                                   cell type = same tissue and individual, different cell type
                                 (a level with no pairs is left out of the figures)
                                 with |difference| of P25, P50, P75 of f2, Spearman r_s and Lin's CCC
  TMC_report.txt                 the printed summary
  fig_TMC_overview.pdf           Fig 5: A densities, B family, C-D variation levels (drawn at print size,
                                 7.0 in wide; include at natural size). The only figure written.

Individuals: L1 male 9 y, L2 female 10 y, L3 female 11 y, L4 male 11 y. With four animals, sex and age are
described, not tested.

f2 = 1 - sigma2_D / sigma2_2 in the overflow-safe form (numerator and denominator divided by
e^(alpha+beta)); alpha = 1/k_off, beta = 1/k_on, gamma = k_eff / p.

Usage:  python main_figure_TMC.py            (defaults: p = 0.15, outdir analysis_TMC)
"""
import argparse
import os
import re
import textwrap
from contextlib import contextmanager
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory

# reference palette: categorical slots 1-6 in fixed order (identity), ink/muted/grid for text and axes
COMP_COLOR = {"immune": "#2a78d6", "stromal": "#eb6834", "endothelial": "#1baf7a", "epithelial": "#eda100",
              "megakaryocyte-erythroid": "#008300", "germ": "#e87ba4"}
DONOR_COLOR = {"L1": "#2a78d6", "L2": "#eb6834", "L3": "#1baf7a", "L4": "#eda100"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
LO, HI = np.array([-7.0, -7.0, -7.0]), np.array([7.0, 7.0, 10.0])   # log-parameter bounds of the fit
# Figure style: the same in every figure script of the manuscript (make_figures.py, make_si_figures.py,
# go_tertile_enrichment.py, main_figure_TS.py, si_figure_tex_TS.py, main_figure_TMS.py, si_figure_TMS.py, main_figure_TMC.py).
# The overview figure (Fig 5) is drawn at its printed size (7.0 in wide), so these font sizes are the printed
# sizes: 8 pt text, 7.5 pt ticks and small labels, 12 pt panel letters.  Include it at natural size:
#     \makebox[\textwidth][c]{\includegraphics{fig_TMC_overview.pdf}}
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


def group_id(r, prefix="TMC"):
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


def cell_stats(prep, g, d):
    """median UMIs per cell, share of UMIs in the 10 highest-mean genes, fraction of flagged barcodes"""
    f = os.path.join(prep, g, f"{g}_cells.csv")
    out = dict(median_umis=np.nan, top10_umi_share=np.nan, frac_contaminated=np.nan)
    if not os.path.exists(f):
        return out
    c = pd.read_csv(f)
    if "n_umis" in c:
        out["median_umis"] = float(c.n_umis.median())
        out["top10_umi_share"] = float(d.Mean_Obs.nlargest(10).sum() / c.n_umis.mean())
    if "possibly_contaminated_barcode_10x" in c:
        out["frac_contaminated"] = float(c.possibly_contaminated_barcode_10x.astype(str).eq("True").mean())
    return out


def symbols(prep, g):
    f = os.path.join(prep, g, f"{g}_genes.csv")
    if not os.path.exists(f):
        return None
    s = pd.read_csv(f)
    return s.set_index("gene")["symbol"] if "symbol" in s else None


def kde(x, grid):
    return gaussian_kde(x)(grid) if len(x) > 2 and np.std(x) > 0 else np.zeros_like(grid)


def lin_ccc(x, y):
    """Lin's concordance correlation coefficient: 1 only if the values are identical
    (penalises reordering AND any shift or scale difference between x and y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxy = np.mean((x - x.mean()) * (y - y.mean()))
    return 2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def compare(a, b):
    """genes fitted in both groups: count, Spearman r_s (order), Lin's CCC (values)"""
    m = a.merge(b, on="Gene", suffixes=("_a", "_b"))
    if len(m) < 20:
        return len(m), np.nan, np.nan
    return len(m), spearmanr(m.f2_a, m.f2_b).correlation, lin_ccc(m.f2_a, m.f2_b)


def load_set(groups_csv, est_dir, prep_dir, p, drop_bound):
    G = pd.read_csv(groups_csv, dtype={"donor": str, "age": str})
    G["group"] = [group_id(r) for r in G.itertuples()]
    genes, rows, missing = {}, [], []
    for r in G.itertuples():
        f = os.path.join(est_dir, f"mle_sizefactor_estimates_{r.group}.csv")
        if not os.path.exists(f):
            missing.append(r.group)
            continue
        d, st = load_group(f, p, drop_bound)
        sym = symbols(prep_dir, r.group)
        d["symbol"] = d.Gene.map(sym) if sym is not None else np.nan
        genes[r.group] = d
        q = np.percentile(d.f2, [25, 50, 75]) if len(d) else [np.nan] * 3
        rows.append({**r._asdict(), **st, "f2_P25": q[0], "f2_median": q[1], "f2_P75": q[2],
                     "frac_f2_gt_0.5": float((d.f2 > 0.5).mean()) if len(d) else np.nan,
                     "rho_f2_vs_mean": spearmanr(d.f2, d.Mean_Obs).correlation if len(d) >= 20 else np.nan,
                     **cell_stats(prep_dir, r.group, d)})
    S = pd.DataFrame(rows).drop(columns="Index")
    say(f"estimates found for {len(S)} / {len(G)} groups" + (f"  MISSING: {', '.join(missing)}" if missing else ""))
    return S, genes


def pair_levels(S, G):
    """pairs of groups differing in ONE factor (individual, tissue or cell type)"""
    rows, idx = [], S.set_index("group")
    for g1, g2 in combinations(idx.index, 2):
        r1, r2 = idx.loc[g1], idx.loc[g2]
        if r1.tissue == r2.tissue and r1.cell_type == r2.cell_type:
            level = "donor"
        elif r1.cell_type == r2.cell_type and r1.donor == r2.donor:
            level = "tissue"
        elif r1.tissue == r2.tissue and r1.donor == r2.donor:
            level = "cell type"
        else:
            continue
        n, rho, ccc = compare(G[g1], G[g2])
        rows.append(dict(level=level, group_a=g1, group_b=g2, shared_genes=n, spearman_f2=rho, lin_ccc_f2=ccc,
                         abs_diff_P25=abs(r1.f2_P25 - r2.f2_P25), abs_diff_median=abs(r1.f2_median - r2.f2_median),
                         abs_diff_P75=abs(r1.f2_P75 - r2.f2_P75),
                         sexes=f"{r1.sex}/{r2.sex}", ages=f"{r1.age}/{r2.age}"))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ drawing (shared by the single
# figures and the combined overview figure, so both always show the same thing)
#
# Text size. The overview figure is drawn at its printed size, OVERVIEW_W x OVERVIEW_H inches, so no
# scaling is needed (OVERVIEW_SCALE = 1): text prints at 8 pt, the smallest labels at 7.5 pt.
OVERVIEW_W, OVERVIEW_H, OVERVIEW_SCALE = 7.0, 6.4, 1.0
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


LEVELS = ["donor", "tissue", "cell type"]
# x tick labels of panels C and D: each pair of groups differs in only this one factor
LEVEL_LAB = {"donor": "between\nlemurs", "tissue": "between\ntissues", "cell type": "between\ncell types"}


def replicate_sets(S):
    return [(k, v.sort_values("donor")) for k, v in S.groupby(["tissue", "cell_type"]) if len(v) > 1]


def draw_replicate_panel(ax, key, v, G, grid, small=False):
    tis, ct = key
    for r in v.itertuples():
        ax.plot(grid, kde(G[r.group].f2.values, grid), color=DONOR_COLOR.get(r.donor, MUTED), lw=mk(1.0),
                label=f"{r.donor} ({str(r.sex)[0].upper()}, {r.age} y)")
    ax.set_title(wrap(f"{tis.replace('_', ' ')}: {ct}", 30), fontsize=fs(8), color=INK)
    ax.set_xlim(0, 1); ax.set_yticks([]); ax.grid(axis="x", color=GRID, lw=mk(0.5))
    ax.legend(frameon=False, fontsize=fs(7.5), loc="upper left")


def draw_density(axs, S, G, comps, grid):
    for ax, comp in zip(axs, comps):
        sub = S[S.compartment == comp]
        for g in sub.group:
            ax.plot(grid, kde(G[g].f2.values, grid), color=COMP_COLOR[comp], lw=mk(0.7), alpha=0.6)
        n = f"({len(sub)} group{'s' if len(sub) != 1 else ''})"
        ax.set_title(f"{wrap(comp, 12)}\n{n}", color=INK, fontsize=fs(8), linespacing=1.0)
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"]); ax.set_xlabel("$f_2$", labelpad=1)
        ax.grid(axis="y", color=GRID, lw=mk(0.6))
    axs[0].set_ylabel("density")


def family_rows(SA):
    return np.where(SA.family == "tissue-specific", SA.cell_type, SA.family)


FAMILY_GAP = 0.9       # empty slots between two families in the family panel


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
        sub = S[S.row == fam].sort_values(["tissue", "donor"], ascending=False)
        ys = y0 + np.arange(len(sub))
        ticks.append(ys.mean())
        for r, y in zip(sub.itertuples(), ys):
            col = COMP_COLOR.get(r.compartment, MUTED)
            ax.plot([r.f2_P25, r.f2_P75], [y] * 2, color=col, lw=mk(0.7), alpha=0.5)
            ax.plot([r.f2_P25, r.f2_P75], [y] * 2, "o", ms=mk(3), mfc="white", mec=col, mew=mk(0.7), ls="none")
            ax.plot(r.f2_median, y, "o", ms=mk(3.6), color=col, mec="white", mew=mk(0.4))
            if labels:
                ax.text(1.06, y, f"{r.tissue.replace('_', ' ')} {r.donor}", va="center", ha="left",
                        fontsize=fs(7.5), color=MUTED, clip_on=False)
        if n < len(order) - 1:                                  # faint rule between families
            ax.axhline(ys[-1] + (FAMILY_GAP + 1) / 2, color=GRID, lw=mk(0.6), zorder=0)
        y0 = ys[-1] + 1 + FAMILY_GAP
    ax.set_yticks(ticks, [wrap(o, 14) for o in order], fontsize=fs(7.5), linespacing=1.0)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.7, y0 - FAMILY_GAP - 0.3)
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
    ax.set_xlim(0.5, len(levels) + 0.5)
    ax.set_ylabel("gene-level agreement"); ax.grid(axis="y", color=GRID, lw=mk(0.6))
    ax.legend(frameon=False, fontsize=fs(8), ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              title="$r_s$: same order of genes\nCCC: same values", title_fontsize=fs(8))


def draw_depth(ax, S):
    S = S[S.median_umis.notna()]
    for comp, col in COMP_COLOR.items():
        v = S[S.compartment == comp]
        if len(v):
            ax.plot(v.median_umis, v.f2_median, "o", ms=mk(5.5), color=col, mec="white", mew=mk(0.6), ls="none",
                    label=comp)
    ax.set_xscale("log"); ax.set_xlabel("median UMIs per cell (group)"); ax.set_ylabel("median $f_2$")
    rs = spearmanr(S.median_umis, S.f2_median).correlation if len(S) > 2 else np.nan
    ax.set_title(f"Spearman $r_s$ = {rs:.2f} ({len(S)} groups)", fontsize=fs(8), color=INK)
    ax.grid(color=GRID, lw=mk(0.6)); ax.legend(frameon=False, fontsize=fs(6.5))


# ------------------------------------------------------------------ figures
def make_figures(S, G, C, out):
    grid = np.linspace(0, 1, 301)
    comps = [c for c in COMP_COLOR if c in set(S.compartment)]

    # ---- overview (Fig 5): A densities, B family, C-D variation levels; drawn at print size, PDF only ----
    with scaled(OVERVIEW_SCALE):
        fig = plt.figure(figsize=(OVERVIEW_W, OVERVIEW_H), layout="constrained")
        fig.get_layout_engine().set(w_pad=0.02, h_pad=0.02, hspace=0.0, wspace=0.0)
        left, right = fig.subfigures(1, 2, width_ratios=[1.9, 1], wspace=0.0)
        top, mid = left.subfigures(2, 1, height_ratios=[1.0, 1.55], hspace=0.0)
        axA = np.atleast_1d(top.subplots(1, len(comps), sharey=True))
        draw_density(axA, S, G, comps, grid)
        axB = right.subplots()
        axB.set_title(" ", fontsize=FS_PANEL, pad=2)            # room for the panel letter above the labels
        draw_family(axB, S, comps, labels=True)
        right.legend(frameon=False, loc="outside lower center", ncol=2, fontsize=fs(8), handletextpad=0.2,
                     columnspacing=0.8)
        axC = axD = None
        if len(C):
            axC, axD = mid.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.15, 1.0]))
            draw_var_percentiles(axC, C); draw_var_agreement(axD, C)
        # panel letters: at the top of each row (subfigure); A and C at the left edge, B and D at their panel
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        inv = fig.transFigure.inverted()
        for ax, sf, lab in [(axA[0], top, "A"), (axB, right, "B"), (axC, mid, "C"), (axD, mid, "D")]:
            if ax is None:
                continue
            x0 = inv.transform((sf.bbox.x0 if lab in "AC" else ax.get_tightbbox(rend).x0, 0))[0]
            y1 = inv.transform((0, sf.bbox.y1))[1]
            fig.text(x0, y1, lab, fontsize=FS_PANEL, fontweight="bold", color=INK, va="top", ha="left",
                     in_layout=False)
        fig.savefig(f"{out}/fig_TMC_overview.pdf")
        plt.close(fig)
        say(f"overview figure -> {out}/fig_TMC_overview.pdf  ({OVERVIEW_W:.1f} x {OVERVIEW_H:.1f} in)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--estimates", default="estimate_TMC")
    ap.add_argument("--groups", default="selected_groups_TMC.csv")
    ap.add_argument("--prepared", default="prepared_TMC")
    ap.add_argument("--p", type=float, default=0.15, help="capture efficiency (10x 3' v2)")
    ap.add_argument("--drop-bound", action="store_true", help="exclude genes at a parameter bound")
    ap.add_argument("--outdir", default="analysis_TMC")
    a = ap.parse_args()
    out = a.outdir
    os.makedirs(out, exist_ok=True)

    say(f"Tabula Microcebus, p = {a.p}" + ("  (genes at a bound dropped)" if a.drop_bound else ""))
    S, G = load_set(a.groups, a.estimates, a.prepared, a.p, a.drop_bound)
    if S.empty:
        return
    S.to_csv(f"{out}/TMC_group_summary.csv", index=False)
    long = pd.concat([d.assign(group=g) for g, d in G.items()])
    long.merge(S[["group", "tissue", "cell_type", "donor", "family", "compartment"]], on="group") \
        .to_csv(f"{out}/TMC_gene_f2.csv.gz", index=False)

    say(f"\nfits: {S.genes_converged.sum()} of {S.genes_fitted.sum()} genes converged "
        f"({100 * S.genes_converged.sum() / S.genes_fitted.sum():.1f}%); at a bound "
        f"{S.genes_at_bound.sum()}; f2 outside (0,1) {S.f2_outside_01.sum()}")
    say(f"genes fitted per group: median {S.genes_fitted.median():.0f} "
        f"(range {S.genes_fitted.min()}-{S.genes_fitted.max()})")
    if S.median_umis.notna().any():
        say(f"median UMIs per cell: median over groups {S.median_umis.median():.0f} "
            f"(range {S.median_umis.min():.0f}-{S.median_umis.max():.0f}); "
            f"top-10-gene UMI share median {S.top10_umi_share.median():.3f}")
    if S.frac_contaminated.notna().any():
        say(f"possibly-contaminated barcodes: median {100 * S.frac_contaminated.median():.1f}% of cells per group "
            f"(max {100 * S.frac_contaminated.max():.1f}%); Spearman r_s with median f2 "
            f"{spearmanr(S.frac_contaminated, S.f2_median, nan_policy='omit').correlation:+.2f}")
    say(f"group median f2: median {S.f2_median.median():.3f}, range {S.f2_median.min():.3f}-{S.f2_median.max():.3f}")
    say(f"Spearman r_s(f2, mean expression) within groups: median {S.rho_f2_vs_mean.median():+.2f}")
    if long.symbol.notna().any():
        say(f"gene symbols available for {long.symbol.notna().mean() * 100:.0f}% of fitted genes")

    say("\ngroups, lowest to highest median f2:")
    say(S.sort_values("f2_median")[["tissue", "cell_type", "donor", "sex", "age", "n_cells", "genes_used",
                                    "f2_median", "median_umis"]].to_string(index=False))

    # variation levels
    C = pair_levels(S, G)
    C.to_csv(f"{out}/TMC_pair_comparisons.csv", index=False)
    if len(C):
        say("\nVARIATION LEVELS (median over pairs): |difference| in each percentile of f2;"
            "\ngene-level Spearman r_s and Lin's CCC over the genes fitted in both groups")
        say("level       pairs   |dP25|   |dP50|   |dP75|     r_s   Lin CCC")
        for lv in LEVELS:
            c = C[C.level == lv]
            say(f"{lv:10s} {len(c):6d}" + ("" if not len(c) else
                f"  {c.abs_diff_P25.median():7.3f}  {c.abs_diff_median.median():7.3f}  "
                f"{c.abs_diff_P75.median():7.3f}  {c.spearman_f2.median():6.2f}  {c.lin_ccc_f2.median():8.2f}"))
        dn = C[C.level == "donor"]
        if len(dn):
            say("\nindividual pairs (same tissue and cell type, two lemurs):")
            say(dn[["group_a", "group_b", "sexes", "ages", "shared_genes", "spearman_f2", "lin_ccc_f2",
                    "abs_diff_P25", "abs_diff_median", "abs_diff_P75"]].round(3).to_string(index=False))
        say("note: four individuals; sex and age are described, not tested.")

    make_figures(S, G, C, out)
    with open(f"{out}/TMC_report.txt", "w") as fh:
        fh.write("\n".join(LOG) + "\n")
    say(f"\nwrote tables, figures and TMC_report.txt to {out}/")


if __name__ == "__main__":
    main()
