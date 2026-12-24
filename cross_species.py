#!/usr/bin/env python3
"""
cross_species.py -- how universal is the switching-noise fraction f2?
Compares Tabula Sapiens (human, 10x 3' v3), Tabula Muris Senis (mouse, 10x 3' v2) and
Tabula Microcebus (mouse lemur, 10x 3' v2) using the outputs of main_figure_TS.py, main_figure_TMS.py
and main_figure_TMC.py.

Reads (run from the repository root, the folder that holds the three Tabula_* folders)
  Tabula_Sapiens/analysis_TS/TS_group_summary.csv,   analysis_TS/TS_gene_f2.csv.gz
  Tabula_Muris_Senis/analysis_TMS/TMS_group_summary.csv, analysis_TMS/TMS_gene_f2.csv.gz   (age-pooled groups only)
  Tabula_Microcebus/analysis_TMC/TMC_group_summary.csv, analysis_TMC/TMC_gene_f2.csv.gz

Genes are matched across species by upper-case gene symbol (a proxy for 1:1 orthologs). If a dataset's
Gene column holds Ensembl ids, pass a two-column csv (gene id, symbol) with --ts-map / --tms-map /
--tmc-map; TMC uses its own 'symbol' column when present.

Cell types are matched by the same row label as panel B of each overview figure: the family, or the
cell type itself for tissue-specific types (compared case-insensitively).

Every pair of groups (all three datasets together) is put in one of five categories (pairs of the same
species and tissue whose cell-type labels differ but share a family, e.g. memory and naive B cells of one
lymph node, fit none of them and are left out):
  within: replicate                same species, tissue and cell type (TS/TMC: other donor; TMS: other age)
  within: same type, other tissue  same species and cell type, other tissue
  within: other type               same species, other cell type
  across: same type                other species, same cell type
  across: other type               other species, other cell type
and compared on
  W1        1-Wasserstein distance between the two f2 distributions (whole shape; = mean |quantile diff|)
  |dP50|    |difference of median f2|
  r_s, CCC  gene-level Spearman and Lin's CCC over the genes fitted in both groups
Only pairs whose two groups share at least 50 genes are used, for every statistic and panel (so panels D, E and
F count the same pairs); cross_pairs.csv lists all pairs, with column 'used' marking those kept.
On loading, the p implied by each gene table (median of Mean_Obs (alpha+beta) / (gamma alpha)) is printed
and compared with --p-ts / --p-tms / --p-tmc, so a table built with another p is caught.
Universality reads as: how close the "across" categories come to the "within: replicate" noise floor.

The pair list written to cross_pairs.csv is also read by p_sensitivity.py (S11C), so both figures use the
same pairs.

Also
  - family medians per species and their rank agreement between species
  - variance of gene-level f2 explained by gene, species and cell type (genes fitted in all three species)
  - p sensitivity: f2 recomputed at p = 0.15 and p = 0.2 for every dataset (gamma = k_eff / p)

Writes (cross_species/)
  cross_group_summary.csv, cross_pairs.csv, cross_family_medians.csv, cross_report.txt
  fig_cross_overview.pdf           Fig 6: A group medians, B-C densities, D-F pair categories
                                   (drawn at print size, 7.0 in wide; include at natural size)

Usage:  python cross_species.py                  (each dataset at its own p: TS 0.2, TMS/TMC 0.15)
        python cross_species.py --common-p 0.15  (recompute f2 at one p for all three)
"""
import argparse
import os
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SP_COLOR = {"human": "#2a78d6", "mouse": "#eb6834", "lemur": "#1baf7a"}
SP_MARK = {"human": "o", "mouse": "s", "lemur": "^"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
CATS = ["within: replicate", "within: same type, other tissue", "within: other type",
        "across: same type", "across: other type"]
CAT_KEY = ["replicate (same species, tissue, cell type)", "same cell type, other tissue",
           "other cell type, same species", "same cell type, other species",
           "other cell type, other species"]                                  # colour key of panels D-F
CAT_COL = ["#86b6ef", "#2a78d6", "#104281", "#f3a17b", "#c24a16"]
QGRID = np.linspace(0.005, 0.995, 100)
MIN_SHARED = 50
# Figure style: the same in every figure script of the manuscript (make_figures.py, make_si_figures.py,
# go_tertile_enrichment.py, main_figure_TS.py, si_figure_tex_TS.py, main_figure_TMS.py, si_figure_TMS.py, main_figure_TMC.py,
# si_figure_TMC.py, cross_species.py)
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
LOG = []


def say(s=""):
    print(s)
    LOG.append(s)


def f2_stable(a, b, g):
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    NE = ((a + b) * A * B - a * b * (np.exp(-b) * A + np.exp(-a) * B)) / C
    P = a**2 * (b + 1) + a * b * (b * g + b + 2) + b**2
    return g * (a + b) * NE / (a * P)


def lin_ccc(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxy = np.mean((x - x.mean()) * (y - y.mean()))
    return 2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def kde(x, grid):
    return gaussian_kde(x)(grid) if len(x) > 2 and np.std(x) > 0 else np.zeros_like(grid)


# ------------------------------------------------------------------ loading
def load(species, adir, prefix, p, map_csv, common_p):
    S = pd.read_csv(f"{adir}/{prefix}_group_summary.csv", dtype={"donor": str})
    if "grouping" in S:                                   # TMS: age-pooled groups only
        S = S[S.grouping == "age"]
    L = pd.read_csv(f"{adir}/{prefix}_gene_f2.csv.gz")
    L = L[L.group.isin(S.group)]
    meta = ["group", "tissue", "cell_type", "donor", "family", "compartment"]
    L = L.drop(columns=[c for c in meta[1:] + ["grouping"] if c in L]).merge(S[meta], on="group")

    sym = L.Gene.astype(str)
    if "symbol" in L and L.symbol.notna().any():
        sym = L.symbol.astype(str).where(L.symbol.notna(), sym)
    if map_csv:
        m = pd.read_csv(map_csv)
        sym = L.Gene.astype(str).map(dict(zip(m.iloc[:, 0].astype(str), m.iloc[:, 1].astype(str)))).fillna(sym)
    L["key"] = sym.str.upper().values
    if L.key.str.startswith("ENS").mean() > 0.5:
        say(f"WARNING {species}: most genes are Ensembl ids -> cross-species gene matching will fail; "
            f"pass a gene->symbol map")

    if "Mean_Obs" in L:                                  # check that the table's gamma was made with this p
        imp = (L.Mean_Obs * (L.alpha + L.beta) / (L.gamma * L.alpha)).median()
        say(f"{species}: p used for gamma = {p}; p implied by the table (Mean_Obs, alpha, beta, gamma) = {imp:.3f}"
            + ("" if abs(imp / p - 1) < 0.1 else "   <-- MISMATCH: pass the implied value with --p-" +
               {"human": "ts", "mouse": "tms", "lemur": "tmc"}[species]))
    L["k_eff"] = L.gamma * p                             # undo the dataset's own p
    for pp in (0.15, 0.2):
        L[f"f2_p{pp}"] = f2_stable(L.alpha.values, L.beta.values, (L.k_eff / pp).values)
    L["f2"] = f2_stable(L.alpha.values, L.beta.values, (L.k_eff / (common_p or p)).values)
    L = L[np.isfinite(L.f2) & (L.f2 > 0) & (L.f2 < 1)].copy()

    for X in (S, L):
        X["species"] = species
        X["row"] = np.where(X.family == "tissue-specific", X.cell_type, X.family)
        X["rk"] = X.row.astype(str).str.lower().str.strip()
    q = L.groupby("group").f2.quantile([0.25, 0.5, 0.75]).unstack()
    S = S.drop(columns=[c for c in ["f2_P25", "f2_median", "f2_P75"] if c in S]) \
         .merge(q.set_axis(["f2_P25", "f2_median", "f2_P75"], axis=1), left_on="group", right_index=True)
    return S, L


# ------------------------------------------------------------------ analyses
def pair_table(S, L):
    Q = {g: np.quantile(d.f2.values, QGRID) for g, d in L.groupby("group")}
    prof = {g: d.groupby("key").f2.median() for g, d in L.groupby("group")}
    recs = S.set_index("group")[["species", "tissue", "cell_type", "rk", "f2_median"]].to_dict("index")
    rows, skipped = [], 0
    for g1, g2 in combinations(list(recs), 2):
        a, b = recs[g1], recs[g2]
        if a["species"] == b["species"]:
            if a["tissue"] == b["tissue"] and a["cell_type"] == b["cell_type"]:
                cat = "within: replicate"
            elif a["rk"] == b["rk"]:
                if a["tissue"] == b["tissue"]:
                    skipped += 1                  # same tissue, same family, other subtype: no clean class
                    continue
                cat = "within: same type, other tissue"
            else:
                cat = "within: other type"
        else:
            cat = "across: same type" if a["rk"] == b["rk"] else "across: other type"
        x, y = prof[g1], prof[g2]
        common = x.index.intersection(y.index)
        rs = ccc = np.nan
        if len(common) >= MIN_SHARED:
            xa, ya = x[common].values, y[common].values
            rs, ccc = spearmanr(xa, ya).correlation, lin_ccc(xa, ya)
        sp = "-".join(sorted([a["species"], b["species"]]))
        rows.append(dict(category=cat, species_pair=sp, group_a=g1, group_b=g2, type_a=a["rk"], type_b=b["rk"],
                         shared_genes=len(common), used=len(common) >= MIN_SHARED,
                         w1=float(np.mean(np.abs(Q[g1] - Q[g2]))),
                         abs_d_median=abs(a["f2_median"] - b["f2_median"]), spearman_f2=rs, lin_ccc_f2=ccc))
    say(f"\npairs left out (same species and tissue, same family, different cell-type label): {skipped}")
    return pd.DataFrame(rows)


def family_table(S):
    F = S.groupby(["rk", "species"]).f2_median.median().unstack()
    F = F[[c for c in SP_COLOR if c in F]]
    F["n_species"] = F.notna().sum(axis=1)
    disp = S.groupby("rk").row.first()
    F.insert(0, "cell_type", disp.reindex(F.index))
    return F.sort_values("n_species", ascending=False)


def variance_partition(L):
    """additive fit f2 ~ gene + species + cell type on (gene, species, type) medians,
    genes fitted in every species; returns R^2 of each factor alone and of the additive model"""
    T = L.groupby(["key", "species", "rk"]).f2.median().reset_index()
    nsp = T.groupby("key").species.nunique()
    T = T[T.key.isin(nsp[nsp == T.species.nunique()].index)]
    if len(T) < 100:
        return None, 0
    y = T.f2.values
    tot = ((y - y.mean()) ** 2).sum()
    out = {}
    for f in ["key", "species", "rk"]:
        fit = T.groupby(f).f2.transform("mean").values
        out[f] = 1 - ((y - fit) ** 2).sum() / tot
    eff = {f: np.zeros(len(T)) for f in ["key", "species", "rk"]}
    mu = y.mean()
    for _ in range(50):                                    # backfitting
        for f in eff:
            r = y - mu - sum(v for k, v in eff.items() if k != f)
            eff[f] = pd.Series(r).groupby(T[f].values).transform("mean").values
    out["additive"] = 1 - ((y - mu - sum(eff.values())) ** 2).sum() / tot
    return out, T.key.nunique()


# ------------------------------------------------------------------ figure (Fig 6)
# Drawn at its printed size, FIG_W x FIG_H inches, in the same style as every other figure of the manuscript:
# 8 pt text, 7.5 pt ticks and small labels, 12 pt panel letters. Include it at natural size:
#     \makebox[\textwidth][c]{\includegraphics{fig_cross_overview.pdf}}
FIG_W, FIG_H = 7.0, 5.5                                    # 0.2 in taller than before: the key has 3 rows
FS_PANEL = 12


def cat_box(ax, P, col, ylabel):
    """one box per pair category; median over pairs on top, number of pairs under each box"""
    data = [P.loc[P.category == c, col].dropna().values for c in CATS]
    bp = ax.boxplot(data, positions=range(len(CATS)), widths=0.62, patch_artist=True, showfliers=False,
                    medianprops=dict(color="white", lw=1.2), whiskerprops=dict(color=MUTED, lw=0.7),
                    capprops=dict(color=MUTED, lw=0.7))
    for b, c in zip(bp["boxes"], CAT_COL):
        b.set_facecolor(c); b.set_edgecolor(c); b.set_alpha(0.9)
    for i, d in enumerate(data):
        if len(d):
            ax.annotate(f"{np.median(d):.3f}" if col == "w1" else f"{np.median(d):.2f}", xy=(i, 1.0),
                        xycoords=ax.get_xaxis_transform(), xytext=(0, -1), textcoords="offset points",
                        ha="center", va="top", fontsize=7.5, color=INK)
    ax.set_xticks(range(len(CATS)), [f"{len(d)}" for d in data], fontsize=7.5)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.6, len(CATS) - 0.4)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.14 * (hi - lo))                 # room for the medians on top
    ax.axvline(2.5, color=MUTED, lw=0.6, ls=":")
    ax.set_ylabel(ylabel); ax.grid(axis="y", color=GRID, lw=0.5)


def make_figure(S, L, P, out):
    fig = plt.figure(figsize=(FIG_W, FIG_H), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, hspace=0.0, wspace=0.0)
    top, mid = fig.subfigures(2, 1, height_ratios=[1, 1.3], hspace=0.0)
    axA, axB, axC = top.subplots(1, 3, gridspec_kw=dict(width_ratios=[0.8, 1, 1]))
    sps = [s for s in SP_COLOR if s in set(S.species)]

    # A: group medians (P25-P75 bars)
    rng = np.random.default_rng(1)
    for i, sp in enumerate(sps):
        v = S[S.species == sp]
        x = i + rng.uniform(-0.22, 0.22, len(v))
        axA.vlines(x, v.f2_P25, v.f2_P75, color=SP_COLOR[sp], lw=0.5, alpha=0.35)
        axA.plot(x, v.f2_median, SP_MARK[sp], ms=2.8, color=SP_COLOR[sp], mec="white", mew=0.3, ls="none")
        axA.text(i, 0.03, f"n={len(v)}\n{v.f2_median.median():.3f}", ha="center", va="bottom", fontsize=7.5,
                 color=INK, linespacing=1.0)
    axA.set_xticks(range(len(sps)), sps); axA.tick_params(axis="x", length=0)
    axA.set_xlim(-0.55, len(sps) - 0.45); axA.set_ylim(0, 1)
    axA.set_ylabel("$f_2$ per group\n(dot: median; bar: P25–P75)")
    axA.grid(axis="y", color=GRID, lw=0.5)
    axA.set_title("groups\n(below: n, median)", color=INK, linespacing=1.0)

    # B: raw densities, C: standardised by median and IQR
    grid = np.linspace(0, 1, 301); zgrid = np.linspace(-5, 2, 301)
    for sp in sps:
        dens, zdens = [], []
        for g in S.group[S.species == sp]:
            f = L.f2.values[L.group.values == g]
            dens.append(kde(f, grid))
            q1, q2, q3 = np.quantile(f, [0.25, 0.5, 0.75])
            zdens.append(kde((f - q2) / (q3 - q1), zgrid) if q3 > q1 else np.zeros_like(zgrid))
        for d in dens:
            axB.plot(grid, d, color=SP_COLOR[sp], lw=0.35, alpha=0.2)
        for d in zdens:
            axC.plot(zgrid, d, color=SP_COLOR[sp], lw=0.35, alpha=0.2)
        axB.plot(grid, np.mean(dens, axis=0), color=SP_COLOR[sp], lw=1.5, label=sp)
        axC.plot(zgrid, np.mean(zdens, axis=0), color=SP_COLOR[sp], lw=1.5, label=sp)
    axB.set_xlim(0, 1); axB.set_xlabel("$f_2$"); axB.set_ylabel("density")
    axB.set_title("every group (thin) and\nspecies mean (thick)", color=INK, linespacing=1.0)
    axB.legend(frameon=False, loc="upper left", handlelength=1.2, handletextpad=0.4, borderaxespad=0.2)
    axB.grid(axis="y", color=GRID, lw=0.5)
    axC.set_xlim(-5, 2); axC.set_xlabel("($f_2$ − median) / IQR"); axC.set_ylabel("density")
    axC.set_title("shape after removing\nlocation and scale", color=INK, linespacing=1.0)
    axC.grid(axis="y", color=GRID, lw=0.5)

    # D-F: pair categories, with one shared colour key for the five categories
    axD, axE, axF = mid.subplots(1, 3)
    cat_box(axD, P, "w1", "$W_1$ between $f_2$ distributions")
    cat_box(axE, P, "spearman_f2", "gene-level Spearman $r_s$")
    cat_box(axF, P, "lin_ccc_f2", "gene-level Lin's CCC")
    for ax, t in [(axD, "whole distribution"), (axE, "same order of genes?"), (axF, "same values of genes?")]:
        ax.set_title(t, color=INK)
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec=c, alpha=0.9, label=l) for c, l in zip(CAT_COL, CAT_KEY)]
    # two columns, filled by column: left = same species (3 categories), right = other species (2)
    mid.legend(handles=handles, loc="outside lower center", ncol=2, frameon=False, handlelength=1.0,
               handletextpad=0.4, columnspacing=2.0,
               title="pairs of groups (number under each box; median over pairs on top; "
                     "left of dotted line: same species)", title_fontsize=8)

    # panel letters at the top of each row, at the left edge of each panel and its labels
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for ax, sf, lab in [(axA, top, "A"), (axB, top, "B"), (axC, top, "C"), (axD, mid, "D"), (axE, mid, "E"),
                        (axF, mid, "F")]:
        x0 = inv.transform((ax.get_tightbbox(rend).x0, 0))[0]
        y1 = inv.transform((0, sf.bbox.y1))[1]
        fig.text(max(x0, 0.002), y1, lab, fontsize=FS_PANEL, fontweight="bold", color=INK, va="top", ha="left",
                 in_layout=False)
    fig.savefig(f"{out}/fig_cross_overview.pdf")
    plt.close(fig)
    say(f"figure -> {out}/fig_cross_overview.pdf  ({FIG_W:.1f} x {FIG_H:.1f} in)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ts", default="Tabula_Sapiens/analysis_TS"); ap.add_argument("--tms", default="Tabula_Muris_Senis/analysis_TMS")
    ap.add_argument("--tmc", default="Tabula_Microcebus/analysis_TMC")
    ap.add_argument("--p-ts", type=float, default=0.2); ap.add_argument("--p-tms", type=float, default=0.15)
    ap.add_argument("--p-tmc", type=float, default=0.15)
    ap.add_argument("--ts-map"); ap.add_argument("--tms-map"); ap.add_argument("--tmc-map")
    ap.add_argument("--common-p", type=float, help="recompute f2 at this p for all datasets")
    ap.add_argument("--outdir", default="cross_species")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    say("f2 at " + (f"common p = {a.common_p}" if a.common_p else
                    f"each dataset's own p (human {a.p_ts}, mouse {a.p_tms}, lemur {a.p_tmc})"))
    parts = [load("human", a.ts, "TS", a.p_ts, a.ts_map, a.common_p),
             load("mouse", a.tms, "TMS", a.p_tms, a.tms_map, a.common_p),
             load("lemur", a.tmc, "TMC", a.p_tmc, a.tmc_map, a.common_p)]
    S = pd.concat([s for s, _ in parts], ignore_index=True)
    L = pd.concat([l for _, l in parts], ignore_index=True)
    S.to_csv(f"{a.outdir}/cross_group_summary.csv", index=False)

    say("\nDISTRIBUTIONS (group medians)")
    say("species  groups  genes/group  median of medians   IQR of medians   frac genes f2>0.5   "
        "median at p=0.15 / 0.2")
    for sp in SP_COLOR:
        v, l = S[S.species == sp], L[L.species == sp]
        say(f"{sp:7s} {len(v):6d}  {l.groupby('group').size().median():11.0f}  {v.f2_median.median():17.3f}   "
            f"{v.f2_median.quantile(0.75) - v.f2_median.quantile(0.25):14.3f}   {(l.f2 > 0.5).mean():17.3f}   "
            f"{l.groupby('group')['f2_p0.15'].median().median():.3f} / {l.groupby('group')['f2_p0.2'].median().median():.3f}")

    P = pair_table(S, L)
    P.to_csv(f"{a.outdir}/cross_pairs.csv", index=False)          # all pairs; 'used' marks those in Fig 6
    # one rule for every panel (D-F) and for S11C: a pair is used only if the two groups share >= MIN_SHARED genes
    say(f"\npairs sharing < {MIN_SHARED} genes (left out of Fig 6 and S11C):")
    for c in CATS:
        v = P[P.category == c]
        say(f"  {c:34s} {int((~v.used).sum()):5d} of {len(v):5d}")
    P = P[P.used]
    say("\nPAIRS OF GROUPS (medians over pairs). Universality = how close 'across' comes to 'replicate'.")
    say(f"{'category':34s} pairs      W1   |dP50|    r_s     CCC")
    for c in CATS:
        v = P[P.category == c]
        if len(v):
            say(f"{c:34s} {len(v):5d}  {v.w1.median():6.3f}  {v.abs_d_median.median():6.3f}  "
                f"{v.spearman_f2.median():5.2f}  {v.lin_ccc_f2.median():6.2f}")
    say("\nacross species, by species pair:")
    for (sp, c), v in P[P.category.str.startswith("across")].groupby(["species_pair", "category"]):
        say(f"  {sp:12s} {c:22s} {len(v):5d}  W1 {v.w1.median():.3f}  r_s {v.spearman_f2.median():.2f}  "
            f"CCC {v.lin_ccc_f2.median():.2f}  shared genes {v.shared_genes.median():.0f}")
    rep_w = P.loc[P.category == "within: replicate", "w1"].median()
    rep_r = P.loc[P.category == "within: replicate", "spearman_f2"].median()
    ac = P[P.category == "across: same type"]
    if len(ac):
        say(f"\nratio to replicate floor (same type, other species): W1 x{ac.w1.median() / rep_w:.1f}, "
            f"r_s {ac.spearman_f2.median():.2f} vs {rep_r:.2f}")

    F = family_table(S)
    F.to_csv(f"{a.outdir}/cross_family_medians.csv")
    Fs = F[F.n_species >= 2]
    say(f"\nCELL TYPES IN >= 2 SPECIES ({len(Fs)}): median f2 (median over groups)")
    say(Fs.round(3).to_string())
    for s1, s2 in combinations([s for s in SP_COLOR if s in F], 2):
        v = F[[s1, s2]].dropna()
        if len(v) >= 4:
            r = spearmanr(v[s1], v[s2])
            say(f"  rank agreement of cell-type medians {s1}-{s2}: r_s = {r.correlation:+.2f} "
                f"(p = {r.pvalue:.2g}, {len(v)} types)")

    vp, ng = variance_partition(L)
    if vp:
        say(f"\nVARIANCE of gene-level f2 ({ng} genes fitted in all species; (gene, species, type) medians):")
        say(f"  R^2 gene alone {vp['key']:.3f}, species alone {vp['species']:.3f}, cell type alone {vp['rk']:.3f}, "
            f"additive gene + species + type {vp['additive']:.3f}")
    else:
        say("\nvariance partition skipped: too few genes shared by all species (check gene ids)")

    make_figure(S, L, P, a.outdir)
    with open(f"{a.outdir}/cross_report.txt", "w") as fh:
        fh.write("\n".join(LOG) + "\n")
    say(f"\nwrote tables, figure and report to {a.outdir}/")


if __name__ == "__main__":
    main()
