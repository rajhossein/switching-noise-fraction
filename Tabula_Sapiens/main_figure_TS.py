#!/usr/bin/env python3
"""
main_figure_TS.py -- switching-noise fraction f2 for all fitted Tabula Sapiens groups.

Reads   estimate_TS/mle_sizefactor_estimates_<group>.csv   (Julia fits)
        selected_groups.csv                                  (tissue, cell_type, donor, family,
                                                              compartment, age, sex)
Writes  (in --outdir, default analysis_TS/)
  TS_group_summary.csv     one row per group: genes fitted / converged / at a bound,
                           f2 quartiles, fraction of genes with f2 > 0.5
  TS_gene_f2.csv.gz        one row per gene per group: alpha, beta, gamma, f2, mean
  TS_pair_comparisons.csv  every pair of groups compared at three levels:
                              donor     = same tissue & cell type, different donor
                              tissue    = same cell type & donor, different tissue
                              cell type = same tissue & donor, different cell type
                           with |difference| of the 25th, 50th and 75th percentiles of f2, and over
                           the genes fitted in both groups: Spearman r_s (same ORDER of genes?) and
                           Lin's concordance correlation coefficient CCC (same VALUES? penalises shifts)
  TS_sex_age_pairs.csv     replicate pairs (same tissue & cell type, two donors): male-female and
                           older-younger differences in median f2 (group and gene level), age gap
  fig_TS_f2_density.png         f2 density of every group, one panel per compartment
  fig_TS_family_medians.png     P25, median and P75 of f2 for each group, by cell-type family
                                (tissue-specific types shown individually)
  fig_TS_donor_replicates.png   the same tissue & cell type from different donors
  fig_TS_variation_levels.png   donor vs tissue vs cell-type differences
  fig_TS_sex_age.png            sex (mixed-sex replicate pairs) and age (difference vs age gap)
  fig_TS_overview.pdf           all of the above in one figure, drawn at print size (7.0 in wide) (A densities, B family, C-D variation
                                levels, E sex, F age); donor replicates stay a separate (SI) figure

Sex and age (last section; formerly sex_age_TS.py). Replicate pairs keep tissue and cell type fixed:
  1. every mixed-sex pair gives d = median f2(male) - median f2(female)  -> Wilcoxon signed-rank
  2. the same at gene level: median over shared genes of f2(male) - f2(female)
  3. every pair gives d = median f2(older) - median f2(younger)  -> Spearman r_s with the age gap
  4. all groups: OLS median f2 ~ cell type + sex + age (donor-level, low power; needs statsmodels)
  Sex and age are donor properties (13 donors), so a null result means "no detectable effect".

f2 uses the overflow-safe form of Eq (9) (numerator and denominator divided by
e^(alpha+beta)); alpha = 1/k_off, beta = 1/k_on, gamma = k_eff / p.

"""
import argparse
import os
import re
import textwrap
from contextlib import contextmanager
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr, wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory

# categorical slots 1-4 of the reference palette (validated: CVD dE >= 9, legend + labels
# carry identity because two slots are below 3:1 contrast on white)
COMP_COLOR = {"immune": "#2a78d6", "stromal": "#eb6834",
              "endothelial": "#1baf7a", "epithelial": "#eda100"}
DONOR_SLOTS = ["#2a78d6", "#eb6834", "#1baf7a"]
# P25 / P50 / P75: one-hue ordinal ramp (validated light->dark)
QUART = [("P25", "#86b6ef"), ("P50", "#2a78d6"), ("P75", "#104281")]
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
LO, HI = np.array([-7.0, -7.0, -7.0]), np.array([7.0, 7.0, 10.0])
# Figure style: the same in every figure script of the manuscript (make_figures.py, make_si_figures.py,
# go_tertile_enrichment.py, main_figure_TS.py). The overview figure is drawn at its printed size (7.0 in wide),
# so these font sizes are the printed sizes: 8 pt text, 7.5 pt ticks and small labels, 12 pt panel letters.
# Include it at natural size:  \makebox[\textwidth][c]{\includegraphics{fig_TS_overview.pdf}}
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


def sanitize(s):
    s = re.sub(r"[^0-9A-Za-z]+", "_", str(s)).strip("_")
    return s or "NA"


def group_id(r, prefix="TS"):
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
    bound = ((np.abs(logs - LO) < 0.01) | (np.abs(logs - HI) < 0.01)).any(axis=1)
    d["at_bound"] = bound
    n_conv = int(d["Converged"].astype(bool).sum())
    d = d[d["Converged"].astype(bool)]
    if drop_bound:
        d = d[~d["at_bound"]]
    d["alpha"], d["beta"] = 1 / d["k_off_Est"], 1 / d["k_on_Est"]
    d["gamma"] = d["k_eff_Est"] / p
    d["f2"] = f2_stable(d.alpha.values, d.beta.values, d.gamma.values)
    stats = dict(genes_fitted=n_fit, genes_valid=int(ok.sum()),
                 genes_converged=n_conv, genes_used=int(len(d)),
                 genes_at_bound=int(bound.sum()),
                 f2_outside_01=int(((d.f2 <= 0) | (d.f2 >= 1) | ~np.isfinite(d.f2)).sum()))
    return d[["Gene", "Mean_Obs", "alpha", "beta", "gamma", "f2", "at_bound"]], stats


def kde(x, grid):
    return gaussian_kde(x)(grid) if len(x) > 2 and np.std(x) > 0 else np.zeros_like(grid)


def lin_ccc(x, y):
    """Lin's concordance correlation coefficient: 1 only if the values are identical
    (penalises reordering AND any shift or scale difference between x and y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxy = np.mean((x - x.mean()) * (y - y.mean()))
    return 2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def compare(a, b):
    """genes fitted in both groups: count, Spearman r_s (order only), Lin's CCC (identity)"""
    m = a.merge(b, on="Gene", suffixes=("_a", "_b"))
    if len(m) < 20:
        return len(m), np.nan, np.nan
    return len(m), spearmanr(m.f2_a, m.f2_b).correlation, lin_ccc(m.f2_a, m.f2_b)

# ------------------------------------------------------------------ drawing (shared by the single
# figures and the combined overview figure, so both always show the same thing)
#
# Text size. The overview figure is drawn at its printed size, OVERVIEW_W x OVERVIEW_H inches, so no
# scaling is needed (OVERVIEW_SCALE = 1): text prints at 8 pt, the smallest labels at 7.5 pt.
OVERVIEW_W, OVERVIEW_H, OVERVIEW_SCALE = 7.0, 7.4, 1.0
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



def cl_case(c):
    """Cell Ontology capitalisation of a lower-case Tabula Sapiens label (B, T, NK, CD4/CD8, DN3, type I/II)."""
    c = re.sub(r"\bcd(\d)\b", lambda m: "CD" + m.group(1), str(c))
    for pat, rep in [(r"\bb cell", "B cell"), (r"\bt cell", "T cell"), (r"\bnk\b", "NK"), (r"\bdn3\b", "DN3"),
                     (r"\btype ii\b", "type II"), (r"\btype i\b", "type I")]:
        c = re.sub(pat, rep, c)
    return c

def wrap(s, width):
    return "\n".join(textwrap.wrap(str(s), width)) or str(s)


def box_kw():
    return dict(showfliers=False, whiskerprops=dict(color=MUTED, lw=mk(1)), capprops=dict(color=MUTED, lw=mk(1)),
                medianprops=dict(color="white", lw=mk(1.6)))


LEVELS = ["donor", "tissue", "cell type"]
# x tick labels of panels C and D: each pair of groups differs in only this one factor
LEVEL_LAB = {"donor": "between\ndonors", "tissue": "between\ntissues", "cell type": "between\ncell types"}


def draw_density(axs, S, genes, comps, grid):
    for ax, comp in zip(axs, comps):
        sub = S[S.compartment == comp]
        for g in sub.group:
            ax.plot(grid, kde(genes[g].f2.values, grid), color=COMP_COLOR[comp], lw=mk(0.6), alpha=0.45)
        ax.set_title(f"{comp}\n({len(sub)} groups)", color=INK, fontsize=fs(8))
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"]); ax.set_xlabel("$f_2$")
        ax.grid(axis="y", color=GRID, lw=mk(0.6))
    axs[0].set_ylabel("density")


FAMILY_GAP = 0.8          # empty space (in group slots) between two cell-type families in panel B
LINE_SLOTS = 1.9          # height of one line of label text in panel B, in group slots
LABEL_WRAP = 24           # characters per line of the panel-B labels


def family_layout(S, line_slots=LINE_SLOTS):
    """panel B layout: every group gets its own row slot (no overlap); families are blocks of slots,
    ordered by their median f2, groups inside a family ordered by their own median f2.
    Returns S with a 'y' column, the family order, the centre of each family block, and the total height."""
    S = S.copy()
    # tissue-specific cell types are shown with Cell Ontology capitalisation, as in S1 Table (item 13)
    S["row"] = np.where(S.family == "tissue-specific", S.cell_type.map(cl_case), S.family)
    order = list(S.groupby("row").f2_median.median().sort_values().index)
    S["y"] = np.nan
    centres, y0 = [], 0.0
    for fam in order:
        sub = S[S.row == fam].sort_values("f2_median")
        n_lines = wrap(fam, LABEL_WRAP).count("\n") + 1
        block = max(len(sub), n_lines * line_slots)          # tall enough for the label as well
        ys = y0 + (block - len(sub)) / 2 + np.arange(len(sub))
        S.loc[sub.index, "y"] = ys
        centres.append(y0 + (block - 1) / 2)
        S.loc[sub.index, "block_lo"] = y0 - 0.5
        S.loc[sub.index, "block_hi"] = y0 + block - 0.5
        y0 += block + FAMILY_GAP
    return S, order, centres, y0 - FAMILY_GAP


def draw_family(ax, S, comps, legend=True, axes_frac=0.8):
    # label room in row slots follows the real row height: one text line ~ 1.25 x font size
    axes_pt = ax.figure.get_figure(root=True).get_size_inches()[1] * axes_frac * 72
    line_slots = LINE_SLOTS
    for _ in range(8):
        height = family_layout(S, line_slots)[3] + FAMILY_GAP
        line_slots = max(1.0, 1.25 * fs(7.5) / (axes_pt / height))
    S, order, centres, height = family_layout(S, line_slots)
    for k, fam in enumerate(order):
        sub = S[S.row == fam]
        lo, hi = sub.block_lo.iloc[0], sub.block_hi.iloc[0]
        if k % 2 == 0:                                       # faint band behind every other family
            ax.axhspan(lo - FAMILY_GAP / 2, hi + FAMILY_GAP / 2, color=GRID, alpha=0.35, lw=0,
                       zorder=0)
        for r in sub.itertuples():
            col = COMP_COLOR[r.compartment]
            ax.plot([r.f2_P25, r.f2_P75], [r.y] * 2, color=col, lw=mk(0.7), alpha=0.5)
            ax.plot([r.f2_P25, r.f2_P75], [r.y] * 2, "o", ms=mk(2.6), mfc="white", mec=col, mew=mk(0.7),
                    ls="none")                                   # P25 and P75: open circles
            ax.plot(r.f2_median, r.y, "o", ms=mk(3.2), color=col, mec="white", mew=mk(0.4))   # P50: filled
    ax.set_yticks(centres, [wrap(o, LABEL_WRAP) for o in order], fontsize=fs(7.5), linespacing=1.0)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_ylim(-0.5 - FAMILY_GAP / 2, height - 0.5 + FAMILY_GAP / 2)
    ax.set_xlim(0, 1.04)
    ax.set_xlabel("$f_2$ of the genes\nin each group")
    ax.grid(axis="x", color=GRID, lw=mk(0.6))
    if legend:
        for comp in comps:
            ax.plot([], [], "o", ms=mk(4.5), color=COMP_COLOR[comp], label=comp)
        ax.plot([], [], "o", ms=mk(4), mfc="white", mec=MUTED, mew=mk(0.8), label="P25 / P75")
        ax.plot([], [], "o", ms=mk(4.5), color=MUTED, mec="white", label="median (P50)")
    return len(order)


def _level_ticks(ax, C, levels, with_n=True, size=7.5):
    ax.set_xticks(range(1, len(levels) + 1),
                  [LEVEL_LAB[l] + (f"\n(n={(C.level == l).sum()})" if with_n else "") for l in levels],
                  fontsize=fs(size), linespacing=1.05)


def draw_var_percentiles(ax, C):
    """|difference| of P25, P50, P75 of f2 between the two groups of each pair"""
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
    """gene-level agreement: Spearman r_s (order) and Lin's CCC (values)"""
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


def short_cell_type(c):
    """compact cell-type name for one-line labels (as in S7 Fig): CD4+, alpha-beta -> αβ, T/B/NK cell"""
    c = str(c).replace("_", " ")
    for a, b in [("cd4-positive", "CD4+"), ("cd8-positive", "CD8+"), (", alpha-beta", " αβ"),
                 (" alpha-beta", " αβ"), ("t cell", "T cell"), ("b cell", "B cell"), ("nk ", "NK "),
                 ("type ii", "type II"), ("type i ", "type I ")]:
        c = c.replace(a, b)
    return c


def text_width(s, size):
    """printed width (inches) of s at font size `size`, measured with the font in use"""
    from matplotlib.textpath import TextPath
    from matplotlib.font_manager import FontProperties
    return TextPath((0, 0), s, size=size, prop=FontProperties()).get_extents().width / 72


def pair_label(cell_type, tissue, da, db, size, width_in):
    """'cell type · tissue (donors)' on one line, the cell type shortened with '…' if it does not fit"""
    ct = short_cell_type(cell_type)
    tail = f" · {str(tissue).replace('_', ' ')} ({str(da).replace('TSP', '')}/{str(db).replace('TSP', '')})"
    while len(ct) > 4 and text_width(ct + tail, size) > width_in:
        ct = ct[:-2].rstrip() + "…" if not ct.endswith("…") else ct[:-2].rstrip() + "…"
    return ct + tail


def draw_sex(ax, mix, fontsize=7.5, label_w=2.0):
    if not len(mix):
        ax.axis("off"); return
    mix = mix.sort_values("d_male_minus_female")
    yy = np.arange(len(mix))
    ax.axvline(0, color=MUTED, lw=mk(0.6))
    ax.plot(mix.d_male_minus_female, yy, "o", ms=mk(4), color="#2a78d6", mec="white", mew=mk(0.5))
    # one line per pair: cell type · tissue (the two donors, TSP numbers)
    ax.set_yticks(yy, [pair_label(c, t, a, b, fs(fontsize), label_w)
                       for t, c, a, b in zip(mix.tissue, mix.cell_type, mix.donor_a, mix.donor_b)],
                  fontsize=fs(fontsize))
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_ylim(-0.6, len(mix) - 0.4)
    ax.set_xlabel("median $f_2$:\nmale $-$ female")
    ax.set_title("Sex (mixed-sex pairs;\ndonors as TSP numbers)", fontsize=fs(8), color=INK, loc="right")


def draw_age(ax, P):
    ax.axhline(0, color=MUTED, lw=mk(0.6))
    for sp, col, mkr, lab in [("FM", "#2a78d6", "o", "M+F"), ("FF", "#eb6834", "s", "F+F"),
                              ("MM", "#1baf7a", "^", "M+M")]:
        q = P[P.sex_pair == sp]
        if len(q):
            ax.plot(q.age_gap, q.d_older_minus_younger, mkr, ms=mk(4), color=col, mec="white", mew=mk(0.5),
                    label=lab, alpha=0.9)
    ax.set_xlabel("age gap between\ndonors (years)")
    ax.set_ylabel("median $f_2$: older $-$ younger")
    ax.set_title("Age (all replicate pairs;\nsexes of the two donors)", fontsize=fs(8), color=INK, pad=14)
    ax.legend(frameon=False, fontsize=fs(8), handletextpad=0.1, borderaxespad=0.0, ncol=3, columnspacing=0.6,
              loc="lower center", bbox_to_anchor=(0.5, 1.0))


def draw_overview(S, genes, C, P, mix, comps, grid, out):
    """one figure: A densities, B family, C-D variation levels, E sex, F age.
    Drawn at its printed size (OVERVIEW_W x OVERVIEW_H inches); saved as PDF only."""
    with scaled(OVERVIEW_SCALE):
        fig = plt.figure(figsize=(OVERVIEW_W, OVERVIEW_H), layout="constrained")
        fig.get_layout_engine().set(w_pad=0.02, h_pad=0.02, hspace=0.0, wspace=0.0)
        left, right = fig.subfigures(1, 2, width_ratios=[1.8, 1], wspace=0.0)
        top, mid, bot = left.subfigures(3, 1, height_ratios=[1.3, 2.0, 3.6], hspace=0.0)
        axA = np.atleast_1d(top.subplots(1, len(comps), sharey=True))
        draw_density(axA, S, genes, comps, grid)
        axB = right.subplots()
        axB.set_title(" ", fontsize=FS_PANEL, pad=2)         # room for the panel letter above the labels
        draw_family(axB, S, comps, axes_frac=0.84)
        right.legend(frameon=False, loc="outside lower center", ncol=2, fontsize=fs(8), handletextpad=0.2,
                     columnspacing=0.8)
        axC = axD = axE = axF = None
        if len(C):
            axC, axD = mid.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.15, 1.0]))
            draw_var_percentiles(axC, C); draw_var_agreement(axD, C)
        if len(P):
            axE, axF = bot.subplots(1, 2, gridspec_kw=dict(width_ratios=[1.0, 0.85]))
            draw_sex(axE, mix, fontsize=7.5, label_w=2.1); draw_age(axF, P)
        # panel letters: at the top of each row (subfigure), at the left edge of the panel and its labels
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        inv = fig.transFigure.inverted()
        for ax, sf, lab in [(axA[0], top, "A"), (axB, right, "B"), (axC, mid, "C"), (axD, mid, "D"),
                            (axE, bot, "E"), (axF, bot, "F")]:
            if ax is None:
                continue
            x0 = inv.transform((ax.get_tightbbox(r).x0, 0))[0]
            if lab in "ACE":
                x0 = inv.transform((sf.bbox.x0, 0))[0]
            y1 = inv.transform((0, sf.bbox.y1))[1]
            fig.text(x0, y1, lab, fontsize=FS_PANEL, fontweight="bold", color=INK, va="top", ha="left",
                     in_layout=False)
        fig.savefig(f"{out}/fig_TS_overview.pdf")
        plt.close(fig)
        print(f"overview figure -> {out}/fig_TS_overview.pdf  ({OVERVIEW_W:.1f} x {OVERVIEW_H:.1f} in)")


def sex_age(S, genes, outdir):
    """sex and age effects from replicate pairs (same tissue & cell type, different donors)"""
    rows = []
    for (tis, ct), v in S.groupby(["tissue", "cell_type"]):
        for (_, x), (_, y) in combinations(v.iterrows(), 2):
            gx, gy = genes[x.group].set_index("Gene").f2, genes[y.group].set_index("Gene").f2
            shared = gx.index.intersection(gy.index)
            if x.sex != y.sex:
                (m, gm), (f, gf) = ((x, gx), (y, gy)) if x.sex == "M" else ((y, gy), (x, gx))
                d_sex = m.f2_median - f.f2_median
                d_sex_gene = float(np.median(gm[shared] - gf[shared]))
            else:
                d_sex = d_sex_gene = np.nan
            o, yng = (x, y) if x.age >= y.age else (y, x)
            rows.append(dict(tissue=tis, cell_type=ct, donor_a=x.donor, donor_b=y.donor,
                             sex_pair="".join(sorted([x.sex, y.sex])), age_gap=o.age - yng.age,
                             d_male_minus_female=d_sex, d_male_minus_female_genes=d_sex_gene,
                             d_older_minus_younger=o.f2_median - yng.f2_median,
                             shared_genes=len(shared)))
    P = pd.DataFrame(rows)
    if P.empty:
        print("\nsex/age: no replicate pairs")
        return P, P
    P.to_csv(f"{outdir}/TS_sex_age_pairs.csv", index=False)

    mix = P.dropna(subset=["d_male_minus_female"])
    print(f"\n---------- SEX AND AGE ----------")
    print(f"replicate pairs: {len(P)}  (mixed-sex: {len(mix)}, same-sex: {len(P) - len(mix)})")
    if len(mix) >= 5:
        w, wg = wilcoxon(mix.d_male_minus_female), wilcoxon(mix.d_male_minus_female_genes)
        print("SEX (male - female, same tissue & cell type):")
        print(f"  median f2 difference: median {mix.d_male_minus_female.median():+.3f}, "
              f"{(mix.d_male_minus_female > 0).sum()}/{len(mix)} pairs male higher, "
              f"Wilcoxon p = {w.pvalue:.2g}")
        print(f"  gene-level difference: median {mix.d_male_minus_female_genes.median():+.3f}, "
              f"Wilcoxon p = {wg.pvalue:.2g}")
    if len(P) >= 5:
        r = spearmanr(P.age_gap, P.d_older_minus_younger)
        print("AGE (older - younger, same tissue & cell type):")
        print(f"  median difference {P.d_older_minus_younger.median():+.3f}, "
              f"{(P.d_older_minus_younger > 0).sum()}/{len(P)} pairs older higher; "
              f"Spearman r_s with age gap = {r.correlation:+.2f}, p = {r.pvalue:.2g}")
    try:
        import statsmodels.formula.api as smf
        m = smf.ols("f2_median ~ C(cell_type) + C(sex) + age", data=S).fit()
        print("ALL GROUPS (OLS, donor-level effects, low power):")
        for k in [c for c in m.params.index if c.startswith("C(sex)") or c == "age"]:
            lo, hi = m.conf_int().loc[k]
            print(f"  {k:12s} {m.params[k]:+.4f}  95% CI [{lo:+.4f}, {hi:+.4f}]  p = {m.pvalues[k]:.2g}")
    except ImportError:
        print("(statsmodels not installed: skipping the all-groups regression)")

    fig, axs = plt.subplots(1, 2, figsize=(8.6, 0.2 * max(len(mix), 12) + 0.8), layout="constrained",
                            gridspec_kw=dict(width_ratios=[1, 1.1]))
    draw_sex(axs[0], mix)
    draw_age(axs[1], P)
    #fig.savefig(f"{outdir}/fig_TS_sex_age.png"); plt.close(fig)
    return P, mix

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--estimates", default="estimate_TS")
    ap.add_argument("--groups", default="selected_groups.csv")
    ap.add_argument("--p", type=float, default=0.2)
    ap.add_argument("--drop-bound", action="store_true")
    ap.add_argument("--outdir", default="analysis_TS")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    G = pd.read_csv(a.groups)
    G["group"] = [group_id(r) for r in G.itertuples()]
    genes, rows, missing = {}, [], []
    for r in G.itertuples():
        f = os.path.join(a.estimates, f"mle_sizefactor_estimates_{r.group}.csv")
        if not os.path.exists(f):
            missing.append(r.group)
            continue
        d, st = load_group(f, a.p, a.drop_bound)
        genes[r.group] = d
        q = np.percentile(d.f2, [25, 50, 75]) if len(d) else [np.nan] * 3
        rows.append({**r._asdict(), **st, "f2_P25": q[0], "f2_median": q[1], "f2_P75": q[2],
                     "frac_f2_gt_0.5": float((d.f2 > 0.5).mean()) if len(d) else np.nan})
    S = pd.DataFrame(rows).drop(columns="Index")
    print(f"groups found: {len(S)} / {len(G)}" + (f"  (missing {len(missing)})" if missing else ""))
    if S.empty:
        return
    S.to_csv(f"{a.outdir}/TS_group_summary.csv", index=False)
    long = pd.concat([d.assign(group=g) for g, d in genes.items()])
    long.merge(G[["group", "tissue", "cell_type", "donor", "family", "compartment"]], on="group") \
        .to_csv(f"{a.outdir}/TS_gene_f2.csv.gz", index=False)
    print(f"genes: {len(long)} gene-group values; converged {S.genes_converged.sum()} of "
          f"{S.genes_fitted.sum()} fitted; at a bound {S.genes_at_bound.sum()}; "
          f"f2 outside (0,1): {S.f2_outside_01.sum()}")

    # ---------- pairwise comparisons at three levels ----------
    comp_rows = []
    idx = S.set_index("group")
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
        n, rho, ccc = compare(genes[g1], genes[g2])
        comp_rows.append(dict(level=level, group_a=g1, group_b=g2, shared_genes=n,
                              spearman_f2=rho, lin_ccc_f2=ccc, abs_diff_P25=abs(r1.f2_P25 - r2.f2_P25),
                              abs_diff_median=abs(r1.f2_median - r2.f2_median),
                              abs_diff_P75=abs(r1.f2_P75 - r2.f2_P75)))
    C = pd.DataFrame(comp_rows)
    C.to_csv(f"{a.outdir}/TS_pair_comparisons.csv", index=False)
    if len(C):
        print("\nmedian over pairs: |difference| in each percentile of f2; gene-level Spearman r_s and"
              "\nLin's CCC over the genes fitted in both groups")
        print("level       pairs   |dP25|   |dP50|   |dP75|     r_s   Lin CCC")
        for lv, c in C.groupby("level"):
            print(f"{lv:10s} {len(c):6d}  {c.abs_diff_P25.median():7.3f}  {c.abs_diff_median.median():7.3f}  "
                  f"{c.abs_diff_P75.median():7.3f}  {c.spearman_f2.median():6.2f}  {c.lin_ccc_f2.median():8.2f}")

    grid = np.linspace(0, 1, 301)

    # ---------- Fig A: densities by compartment ----------
    comps = [c for c in COMP_COLOR if c in set(S.compartment)]
    fig, axs = plt.subplots(1, len(comps), figsize=(3.0 * len(comps), 2.6), sharey=True,
                            layout="constrained")
    draw_density(np.atleast_1d(axs), S, genes, comps, grid)
    #fig.savefig(f"{a.outdir}/fig_TS_f2_density.png"); plt.close(fig)

    # ---------- Fig B: P25 / median / P75 of f2 by family ----------
    height = family_layout(S)[3]
    fig, ax = plt.subplots(figsize=(7.5, 0.11 * height + 1.4), layout="constrained")
    draw_family(ax, S, comps)
    fig.legend(frameon=False, loc="outside lower center", ncol=len(comps) + 2, fontsize=8)
    #fig.savefig(f"{a.outdir}/fig_TS_family_medians.png"); plt.close(fig)

    # ---------- Fig C: donor replicates ----------
    reps = [(k, v) for k, v in S.groupby(["tissue", "cell_type"]) if len(v) > 1]
    if reps:
        nc = 4; nr = int(np.ceil(len(reps) / nc))
        fig, axs = plt.subplots(nr, nc, figsize=(3.0 * nc, 2.2 * nr), layout="constrained",
                                squeeze=False)
        for ax, ((tis, ct), v) in zip(axs.flat, reps):
            v = v.sort_values("donor")
            for col, r in zip(DONOR_SLOTS, v.itertuples()):
                ax.plot(grid, kde(genes[r.group].f2.values, grid), color=col, lw=1.6,
                        label=f"{r.donor} ({r.sex}, {r.age})")
            cmp = [compare(genes[x], genes[y]) for x, y in combinations(v.group, 2)]
            rhos, cccs = [c[1] for c in cmp], [c[2] for c in cmp]
            ax.set_title(f"{tis.replace('_', ' ')}: {ct}\nSpearman $r_s$ = {np.nanmean(rhos):.2f}, Lin's CCC = {np.nanmean(cccs):.2f}",
                         fontsize=8, color=INK)
            ax.set_xlim(0, 1); ax.set_yticks([]); ax.legend(frameon=False, fontsize=6.5, loc="upper left")
        for ax in list(axs.flat)[len(reps):]:
            ax.axis("off")
        fig.supxlabel("$f_2$", fontsize=9)
        #fig.savefig(f"{a.outdir}/fig_TS_donor_replicates.png"); plt.close(fig)

    # ---------- Fig D: variation at three levels ----------
    if len(C):
        fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.2), layout="constrained",
                                gridspec_kw=dict(width_ratios=[1.5, 1.1]))
        draw_var_percentiles(axs[0], C); draw_var_agreement(axs[1], C)
        #fig.savefig(f"{a.outdir}/fig_TS_variation_levels.png"); plt.close(fig)

    # ---------- sex and age ----------
    P, mix = sex_age(S, genes, a.outdir)

    # ---------- everything in one figure (donor replicates stay separate: too many panels) ----------
    draw_overview(S, genes, C, P, mix, comps, grid, a.outdir)

    print(f"\nwrote tables and figures to {a.outdir}/")


if __name__ == "__main__":
    main()
