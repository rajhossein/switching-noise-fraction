#!/usr/bin/env python3
"""
summarise_bootstrap.py -- bootstrap standard errors of f2 and the agreement between groups that estimation
noise alone would produce.

Inputs
  --boot      one or more CSV files of bootstrap refits (glob allowed). Either refits from a bootstrap over
              cells (columns Gene, rep, Mean_Obs, k_on_Est, k_off_Est, k_eff_Est, Converged; group taken from the
              file name boot_<GROUP>__rNNN.csv) or the parametric runs of run_pboot.py (columns group, b, Gene, kon, koff, keff).
  --estimates folder with the original fits (mle_sizefactor_estimates_<GROUP>.csv)
  --pairs     TS_pair_comparisons.csv (observed pair statistics, for comparison)
  --p         capture efficiency used for f2 (0.2 for Tabula Sapiens)
  --label     text for the figure title ('nonparametric bootstrap over cells' or 'parametric bootstrap')
Outputs (in --out)
  boot_gene_se.csv        per gene: f2 of the original fit, replicates in which the gene passed the filter,
                          bootstrap mean, standard error (SD over replicates), 2.5% and 97.5% percentiles
  boot_group_summary.csv  per group: median SE, SE by f2 tertile, fraction of genes with SE < 0.05, ...
  boot_noise_pairs.csv    agreement between two bootstrap replicates of the SAME group (noise only)
  boot_numbers.txt        the numbers quoted in the manuscript
  fig_bootstrap_f2.pdf/.png
"""
import argparse, glob, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--boot", nargs="+", required=True)
ap.add_argument("--estimates", required=True)
ap.add_argument("--pairs", required=True)
ap.add_argument("--p", type=float, default=0.2)
ap.add_argument("--min-reps", type=float, default=0.8, help="SE only for genes kept in >= this share of replicates")
ap.add_argument("--label", default="bootstrap")
ap.add_argument("--out", default="bootstrap_summary")
ap.add_argument("--names", nargs="*", default=[], help="display names, GROUP=label")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)


def f2_from_rates(kon, koff, keff, p):
    al, be, g = 1 / np.asarray(koff, float), 1 / np.asarray(kon, float), np.asarray(keff, float) / p
    A, B, C = -np.expm1(-al), -np.expm1(-be), -np.expm1(-(al + be))
    P = al**2 * (be + 1) + al * be * (be * g + be + 2) + be**2
    return g * (al + be) / (al * P) * ((al + be) * A * B - al * be * (np.exp(-be) * A + np.exp(-al) * B)) / C


def ccc(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxy = np.mean((x - x.mean()) * (y - y.mean()))
    return 2 * sxy / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)


def compare(x, y):
    """x, y: Series of f2 indexed by gene -> the statistics of the pair comparisons (all genes / shared genes)."""
    sh = x.index.intersection(y.index)
    return dict(shared=len(sh), spearman=spearmanr(x[sh], y[sh])[0], ccc=ccc(x[sh], y[sh]),
                dP25=abs(x.quantile(.25) - y.quantile(.25)), dP50=abs(x.median() - y.median()),
                dP75=abs(x.quantile(.75) - y.quantile(.75)))


# ---------------- read bootstrap refits
frames = []
for pat in a.boot:
    for f in sorted(glob.glob(pat)):
        d = pd.read_csv(f)
        if "k_on_Est" in d:                                  # refits of a bootstrap over cells
            m = re.match(r"boot_(.+)__r(\d+)\.csv$", os.path.basename(f))
            d = d.rename(columns={"k_on_Est": "kon", "k_off_Est": "koff", "k_eff_Est": "keff", "rep": "b"})
            d["group"] = m.group(1)
        frames.append(d[["group", "b", "Gene", "kon", "koff", "keff"]])
if not frames:
    sys.exit("no bootstrap files found")
B = pd.concat(frames, ignore_index=True)
B["f2"] = f2_from_rates(B.kon, B.koff, B.keff, a.p)
B = B[np.isfinite(B.f2)]
groups = sorted(B.group.unique())
nrep = B.groupby("group").b.nunique()

# ---------------- original fits
orig = {}
for g in groups:
    e = pd.read_csv(os.path.join(a.estimates, f"mle_sizefactor_estimates_{g}.csv"))
    e["f2"] = f2_from_rates(e.k_on_Est, e.k_off_Est, e.k_eff_Est, a.p)
    orig[g] = e.set_index("Gene")

# ---------------- per-gene standard errors
rows = []
for g in groups:
    Bg = B[B.group == g]
    st = Bg.groupby("Gene").f2.agg(n_reps="size", boot_mean="mean", se="std",
                                    lo=lambda v: v.quantile(.025), hi=lambda v: v.quantile(.975))
    o = orig[g]
    st = st.join(o[["f2", "Mean_Obs"]].rename(columns={"f2": "f2_fit", "Mean_Obs": "mean_umi"}), how="right")
    st["n_reps"] = st.n_reps.fillna(0).astype(int)
    st["group"] = g
    st["B"] = nrep[g]
    rows.append(st.reset_index())
S = pd.concat(rows, ignore_index=True)
S["se_ok"] = S.n_reps >= a.min_reps * S.B
S.to_csv(os.path.join(a.out, "boot_gene_se.csv"), index=False, float_format="%.6g")

# ---------------- group summaries
gs = []
for g in groups:
    s = S[(S.group == g) & S.se_ok]
    t = pd.qcut(s.f2_fit.rank(method="first"), 3, labels=["low", "mid", "high"])
    gs.append(dict(group=g, B=int(nrep[g]), genes_fitted=int((S.group == g).sum()), genes_with_se=len(s),
                   median_se=s.se.median(), q90_se=s.se.quantile(.9), frac_se_lt_005=(s.se < 0.05).mean(),
                   median_se_low=s.se[t == "low"].median(), median_se_mid=s.se[t == "mid"].median(),
                   median_se_high=s.se[t == "high"].median(),
                   spearman_se_mean=spearmanr(s.se, s.mean_umi)[0],
                   median_abs_bias=np.median(np.abs(s.boot_mean - s.f2_fit))))
GS = pd.DataFrame(gs)
GS.to_csv(os.path.join(a.out, "boot_group_summary.csv"), index=False, float_format="%.4g")

# ---------------- agreement produced by estimation noise alone: two replicates of the same group
noise = []
for g in groups:
    Bg = B[B.group == g]
    reps = sorted(Bg.b.unique())
    for i in range(0, len(reps) - 1, 2):                    # disjoint pairs of replicates
        x = Bg[Bg.b == reps[i]].set_index("Gene").f2
        y = Bg[Bg.b == reps[i + 1]].set_index("Gene").f2
        noise.append(dict(group=g, b1=reps[i], b2=reps[i + 1], **compare(x, y)))
NZ = pd.DataFrame(noise)
NZ.to_csv(os.path.join(a.out, "boot_noise_pairs.csv"), index=False, float_format="%.5g")

# ---------------- observed pairs between the bootstrapped groups, and z-scores of gene-wise differences
P = pd.read_csv(a.pairs)
obs = P[P.group_a.isin(groups) & P.group_b.isin(groups)]
donor_all = P[P.level == "donor"]
zrows = []
for r in obs.itertuples():
    sa, sb = S[(S.group == r.group_a) & S.se_ok].set_index("Gene"), S[(S.group == r.group_b) & S.se_ok].set_index("Gene")
    sh = sa.index.intersection(sb.index)
    z = (sa.loc[sh, "f2_fit"] - sb.loc[sh, "f2_fit"]) / np.sqrt(sa.loc[sh, "se"] ** 2 + sb.loc[sh, "se"] ** 2)
    zrows.append(dict(group_a=r.group_a, group_b=r.group_b, level=r.level, shared_with_se=len(sh),
                      frac_abs_z_gt_196=float((np.abs(z) > 1.96).mean()), median_abs_z=float(np.median(np.abs(z)))))
Z = pd.DataFrame(zrows)
Z.to_csv(os.path.join(a.out, "boot_pair_z.csv"), index=False, float_format="%.4g")

# ---------------- numbers for the text
with open(os.path.join(a.out, "boot_numbers.txt"), "w") as fh:
    def w(s=""):
        print(s); fh.write(s + "\n")
    w(f"{a.label}; p = {a.p}; groups: {', '.join(groups)}")
    w(GS.to_string(index=False))
    w("\nNoise only (two replicates of the same group), median over replicate pairs:")
    w(NZ.groupby("group")[["shared", "spearman", "ccc", "dP25", "dP50", "dP75"]].median().to_string())
    w("\nObserved pairs among these groups (from the pair table):")
    w(obs[["level", "group_a", "group_b", "shared_genes", "spearman_f2", "lin_ccc_f2", "abs_diff_P25",
           "abs_diff_median", "abs_diff_P75"]].to_string(index=False))
    w("\nAll 29 donor pairs (medians): r_s %.3f  CCC %.3f  |dP25| %.4f  |dP50| %.4f  |dP75| %.4f" % (
        donor_all.spearman_f2.median(), donor_all.lin_ccc_f2.median(), donor_all.abs_diff_P25.median(),
        donor_all.abs_diff_median.median(), donor_all.abs_diff_P75.median()))
    w("\nGene-wise differences between the observed pairs, in units of their combined bootstrap SE:")
    w(Z.to_string(index=False))

# ---------------- figure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "mathtext.default": "regular", "axes.unicode_minus": False, "font.size": 8,
                     "axes.linewidth": 0.6, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
GCOL = ["#2a78d6", "#d9551f", "#1baf7a", "#eda100", "#6a5bd0", "#7c7b74", "#c2185b", "#00838f"]


NAMES = dict(x.split("=", 1) for x in a.names)


def short(g):
    if g in NAMES:
        return NAMES[g]
    p = g.split("__")
    return f"{p[2].replace('_', ' ')} · {p[1].replace('_', ' ')} · {p[3]}"


import matplotlib.colors as mcolors
import matplotlib.patheffects as pe
from matplotlib.ticker import MaxNLocator
fig = plt.figure(figsize=(6.3, 4.6))
axA = fig.add_axes([0.08, 0.58, 0.38, 0.36])
axB = fig.add_axes([0.58, 0.58, 0.38, 0.36])
axC = fig.add_axes([0.08, 0.14, 0.38, 0.27])
axD = fig.add_axes([0.58, 0.14, 0.38, 0.27])
gcol = {g: GCOL[k % len(GCOL)] for k, g in enumerate(groups)}
gid = {g: short(g).split(":")[0] if ":" in short(g) else str(k + 1) for k, g in enumerate(groups)}   # IDs under C, D
by_size = list(S[S.se_ok].group.value_counts().index)                  # largest group first
for k, g in enumerate(groups):
    s = S[(S.group == g) & S.se_ok]
    c, zp = gcol[g], 1 + 0.1 * by_size.index(g)                           # larger groups drawn beneath smaller ones
    axA.scatter(s.f2_fit, s.se, s=5, color=c, alpha=0.55, lw=0, label=short(g), zorder=zp)
    axB.scatter(s.mean_umi, s.se, s=5, color=c, alpha=0.55, lw=0, zorder=zp)
    for ax, x in [(axA, s.f2_fit), (axB, np.log10(s.mean_umi))]:
        q = pd.qcut(x.rank(method="first"), 10, labels=False)          # deciles of x: median SE per decile
        bx = x.groupby(q).median().to_numpy(); by = s.se.groupby(q).median().to_numpy()
        ax.plot(bx if ax is axA else 10 ** bx, by, color=c, lw=1.4, marker="o", ms=2.5, zorder=3,
                path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])   # white edge: visible over own points
axA.set_xlabel("$f_2$ of the original fit"); axA.set_ylabel("bootstrap SE of $f_2$")
axA.set_xlim(-0.02, 1.02)
axB.set_xscale("log"); axB.set_xlabel("mean UMI count"); axB.set_ylabel("bootstrap SE of $f_2$")
for ax in (axA, axB):
    ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))   # round steps (0.05), not 0.025
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.legend(*axA.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, 0.995),
           ncol=min(len(groups), 3), frameon=False, fontsize=7, markerscale=2, handletextpad=0.2,
           columnspacing=1.5)                                            # groups, above A and B
# C, D: two bootstrap replicates of the same group (estimation error only), one box per group, coloured as in A, B
w = 0.8 / len(groups)
off = {g: (k - (len(groups) - 1) / 2) * w for k, g in enumerate(groups)}


def group_boxes(ax, mets):
    for j, (nm, _) in enumerate(mets):
        for g in groups:
            c = gcol[g]
            ax.boxplot([NZ.loc[NZ.group == g, nm].to_numpy()], positions=[j + off[g]], widths=0.75 * w,
                       showfliers=False, patch_artist=True, manage_ticks=False,
                       boxprops=dict(facecolor=mcolors.to_rgba(c, 0.35), edgecolor=c, lw=0.7),
                       medianprops=dict(color=INK, lw=1), whiskerprops=dict(color=c, lw=0.7),
                       capprops=dict(color=c, lw=0.7))
    ax.set_xticks([j + off[g] for j in range(len(mets)) for g in groups],
                  [gid[g] for _ in mets for g in groups], fontsize=7)    # first row: the group
    ax.set_xlim(-0.5, len(mets) - 0.5)
    sec = ax.secondary_xaxis(-0.17)                                      # second row: the statistic
    sec.set_xticks(range(len(mets)), [m[1] for m in mets])
    sec.tick_params(length=0); sec.spines["bottom"].set_visible(False)


group_boxes(axC, [("dP25", "P25"), ("dP50", "P50"), ("dP75", "P75")])   # C: percentile differences
axC.set_ylabel("|difference in $f_2$ percentile|")
group_boxes(axD, [("spearman", "Spearman $r_s$"), ("ccc", "Lin's CCC")])   # D: gene-level agreement
axD.set_ylabel("gene-level agreement")
lo = NZ[["spearman", "ccc"]].min().min()                                 # D: from a round tick below the data
axD.set_ylim(max(t for t in MaxNLocator(nbins=4, steps=[1, 2, 5, 10]).tick_values(lo, 1.0) if t < lo), 1.0)
axD.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 5, 10]))  # up to 1, perfect agreement
for ax in (axC, axD):
    ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.text(0.5, -0.005, "C, D: two bootstrap replicates of the same group (estimation error only)",
         ha="center", va="bottom", fontsize=7, color=MUTED)
for x, y, l in [(0.005, 0.985, "A"), (0.505, 0.985, "B"), (0.005, 0.47, "C"), (0.505, 0.47, "D")]:
    fig.text(x, y, l, fontsize=12, fontweight="bold", va="top")
fig.savefig(os.path.join(a.out, "fig_bootstrap_f2.pdf"), bbox_inches="tight", pad_inches=0.03)
fig.savefig(os.path.join(a.out, "fig_bootstrap_f2.png"), dpi=200, bbox_inches="tight", pad_inches=0.03)
print("wrote", a.out)
