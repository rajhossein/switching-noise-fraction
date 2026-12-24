"""
Distribution of alpha = T_on/T_M and beta = T_off/T_M inferred from
allele-specific scRNA-seq (Larsson et al., Nature 565, 251-254 (2019), Suppl. Table).
The table's rates are normalised to the mRNA degradation rate, so
alpha = 1/(normalised off-rate) and beta = 1/(normalised on-rate).

Usage:  python alpha_beta_range.py 41586_2018_836_MOESM3_ESM.xlsx
Output: alpha_beta_distribution.pdf (S3 Fig) and a summary printed to screen.

The figure is drawn at its printed size (6.3 in wide, as all supporting-information figures) in the same
style as every other figure of the manuscript: Arial, 8 pt text, 7.5 pt tick labels, 12 pt panel letters.
Include it at natural size:  \\includegraphics{alpha_beta_distribution.pdf}
"""
import re
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

FILE = sys.argv[1] if len(sys.argv) > 1 else "41586_2018_836_MOESM3_ESM.xlsx"
COL = "Maximum likelihood (kon, koff, ksyn)"          # column header in the file
NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|nan|inf", re.I)

# parameter window used in the main-text figures
A_MIN, A_MAX = 1e-3, 1e2      # alpha range of the contour plots
B_MIN, B_MAX = 1e-3, 1e2      # beta range of the contour plots

# Figure style: the same in every figure script of the manuscript
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,                 # editable, searchable text in the PDF
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.cal": "sans", "mathtext.sf": "sans", "mathtext.default": "regular",
    "axes.unicode_minus": False,
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 8,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "savefig.dpi": 600})
FIG_W, FIG_H = 6.3, 2.5            # printed size (inches)
FS_PANEL = 12
ALPHA_LABEL = r"$\alpha = T_{\mathrm{on}}/T_M$"
BETA_LABEL = r"$\beta = T_{\mathrm{off}}/T_M$"
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c"]


def parse(s):
    v = [float(x) for x in NUM.findall(str(s))]
    return v if len(v) == 3 else [np.nan] * 3


# ---------------- read data ----------------
sheets = pd.ExcelFile(FILE).sheet_names
data = {}
for s in sheets:
    p = np.array(pd.read_excel(FILE, sheet_name=s)[COL].apply(parse).tolist())
    alpha, beta = 1.0 / p[:, 1], 1.0 / p[:, 0]
    ok = np.isfinite(alpha) & np.isfinite(beta) & (alpha > 0) & (beta > 0)
    data[s] = (alpha[ok], beta[ok])

a_all = np.concatenate([data[s][0] for s in sheets])
b_all = np.concatenate([data[s][1] for s in sheets])

# ---------------- summary ----------------
def stats(v):
    q = np.percentile(v, [0, 5, 50, 95, 100])
    return "min={:.3g}  5%={:.3g}  median={:.3g}  95%={:.3g}  max={:.3g}".format(*q)

for s in sheets:
    a, b = data[s]
    print(f"{s:9s} n={len(a):5d}  alpha: {stats(a)}")
    print(f"{'':9s} {'':7s}  beta : {stats(b)}")
print(f"{'All':9s} n={len(a_all):5d}  alpha: {stats(a_all)}")
print(f"{'':9s} {'':7s}  beta : {stats(b_all)}")

in_a = (a_all >= A_MIN) & (a_all <= A_MAX)
in_b = (b_all >= B_MIN) & (b_all <= B_MAX)
print(f"\nalpha in [{A_MIN:g},{A_MAX:g}]           : {100*in_a.mean():.1f}%")
print(f"beta  in [{B_MIN:g},{B_MAX:g}]           : {100*in_b.mean():.1f}%")
print(f"both inside the (alpha,beta) window    : {100*(in_a & in_b).mean():.1f}%")
print(f"beta > alpha (promoter mostly OFF)      : {100*(b_all > a_all).mean():.1f}%")

# ---------------- figure (S3 Fig, drawn at printed size) ----------------
fig, axes = plt.subplots(1, 3, figsize=(FIG_W, FIG_H), layout="constrained")
fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.04)
LOG_TICKS = matplotlib.ticker.LogLocator(numticks=7)


def log_axis(axis):
    axis.set_major_locator(matplotlib.ticker.LogLocator(base=10, numticks=7))
    axis.set_minor_locator(matplotlib.ticker.LogLocator(base=10, subs="auto", numticks=20))
    axis.set_minor_formatter(matplotlib.ticker.NullFormatter())


def loghist(ax, key, label):
    allv = a_all if key == 0 else b_all
    bins = np.logspace(np.log10(allv.min()), np.log10(allv.max()), 60)
    for s, c in zip(sheets, COLORS):
        v = data[s][key]
        ax.hist(v, bins=bins, histtype="step", lw=1.0, color=c, weights=np.full(len(v), 1.0 / len(v)))
    lo, hi = (A_MIN, A_MAX) if key == 0 else (B_MIN, B_MAX)
    ax.axvspan(lo, hi, color="0.94", zorder=0, lw=0)
    ax.set_xlim(5e-4, 1e3)
    ax.set_xscale("log")
    log_axis(ax.xaxis)
    ax.set_xlabel(label)
    ax.set_ylabel("fraction of genes")


loghist(axes[0], 0, ALPHA_LABEL)
loghist(axes[1], 1, BETA_LABEL)

ax = axes[2]
for s, c in zip(sheets, COLORS):
    a, b = data[s]
    ax.scatter(a, b, s=1.2, alpha=0.25, color=c, rasterized=True, linewidths=0)
ax.add_patch(plt.Rectangle((A_MIN, B_MIN), A_MAX - A_MIN, B_MAX - B_MIN,
                           fill=False, ls="--", lw=0.8, color="k"))
ax.set(xscale="log", yscale="log", xlabel=ALPHA_LABEL, ylabel=BETA_LABEL,
       xlim=(5e-4, 1e3), ylim=(5e-4, 1e3))
log_axis(ax.xaxis)
log_axis(ax.yaxis)

# one legend for all three panels, under the figure
handles = [Line2D([], [], color=c, lw=1.2, label=f"{s} (n = {len(data[s][0])})")
           for s, c in zip(sheets, COLORS)]
extra = [plt.Rectangle((0, 0), 1, 1, fc="0.94", ec="none", label="range of the Fig 2 axes"),
         plt.Rectangle((0, 0), 1, 1, fill=False, ls="--", lw=0.8, ec="k", label="(α, β) window of Fig 2")]
order = handles + extra
if len(handles) == 3:                     # legend fills by column: row 1 the alleles, row 2 the two ranges
    order = [handles[0], extra[0], handles[1], extra[1], handles[2]]
fig.legend(handles=order, loc="outside lower center", ncol=3, frameon=False, handlelength=1.4,
           handletextpad=0.4, columnspacing=1.6)

# panel letters at the top left of each panel and its labels
fig.canvas.draw()
rend = fig.canvas.get_renderer()
inv = fig.transFigure.inverted()
for ax, lab in zip(axes, "ABC"):
    x0 = inv.transform((ax.get_tightbbox(rend).x0, 0))[0]
    fig.text(max(x0, 0.002), 0.995, lab, fontsize=FS_PANEL, fontweight="bold", va="top", ha="left",
             in_layout=False)
fig.savefig("alpha_beta_distribution.pdf")
plt.close(fig)
print(f"\nfigure -> alpha_beta_distribution.pdf  ({FIG_W:.1f} x {FIG_H:.1f} in)")
