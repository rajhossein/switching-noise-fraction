#!/usr/bin/env python3
"""S12 Fig: GO terms of the f2 tertiles before and after matching genes for expression level.
Inputs: out/go_f2.csv.gz, out/go_decile.csv.gz, out/members_*.csv.gz, term_comparison.csv
(written by go_expr_control.py and compare_terms.py)."""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "mathtext.default": "regular", "axes.unicode_minus": False, "font.size": 8,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
COL = {"low": "#2a78d6", "mid": "#8a8984", "high": "#d9551f"}
T = ["low", "mid", "high"]

tc = pd.read_csv("term_comparison.csv")
cnt, mean = {}, {}
for mode in ["f2", "decile"]:
    d = pd.read_csv(f"out/go_{mode}.csv.gz")
    groups = sorted(d.group.unique())
    cnt[mode] = (d[d.significant & d.specific].groupby(["group", "tertile"]).size().unstack(fill_value=0)
                 .reindex(index=groups, columns=T, fill_value=0))
    m = pd.read_csv(f"out/members_{mode}.csv.gz")
    mean[mode] = m.groupby(["group", "tertile"]).Mean_Obs.median().unstack()[T]

W, H = 6.3, 4.7
fig = plt.figure(figsize=(W, H))
# ---------------- A: dumbbell, groups in which each S10 Fig term is significant in its own tertile
lab_w = 2.45
axA = fig.add_axes([lab_w / W, 0.55 / H, 1.55 / W, 3.85 / H])
rows = list(tc.itertuples())
ys = []
y = 0
for i, r in enumerate(rows):
    if i == 10:
        y += 0.8                                     # gap between the low and the high block
    ys.append(y); y += 1
ys = np.array(ys)
for r, yy in zip(rows, ys):
    c = COL[r.tertile]
    axA.plot([r.f2_n, r.decile_n], [yy, yy], color=c, lw=0.8, alpha=0.55, zorder=1, solid_capstyle="round")
    axA.plot(r.f2_n, yy, "o", ms=4.2, mfc="white", mec=c, mew=0.9, zorder=3)
    axA.plot(r.decile_n, yy, "o", ms=4.2, color=c, mec="white", mew=0.4, zorder=4)
    if r.term == "cytoplasmic translation":
        axA.text(18, yy - 0.62, f"after matching: low tertile in {int(r.decile_other_max)} groups",
                 fontsize=7, color=MUTED, ha="center", va="center")
axA.set_yticks(ys, [r.term if len(r.term) < 45 else r.term.replace("ubiquitin-dependent ", "ubiquitin-dependent\n")
                    for r in rows], fontsize=7.5)
for lab, r in zip(axA.get_yticklabels(), rows):
    lab.set_color(INK)
axA.set_ylim(ys[-1] + 0.7, -0.7)
axA.set_xlim(-1.5, 40)
axA.set_xticks([0, 10, 20, 30, 40])
axA.set_xlabel("groups (of 40) in which the term is\nsignificant in its own tertile", fontsize=8)
axA.grid(axis="x", color=GRID, lw=0.5, zorder=0)
axA.tick_params(axis="y", length=0)
for sp in ["top", "right", "left"]:
    axA.spines[sp].set_visible(False)
# block labels to the left of the term names
fig.text(0.012, (0.55 + 3.85 * (1 - (np.mean(ys[:10]) + 0.7) / (ys[-1] + 1.4))) / H, "low $f_2$",
         rotation=90, ha="left", va="center", color=COL["low"], fontsize=8, fontweight="bold")
fig.text(0.012, (0.55 + 3.85 * (1 - (np.mean(ys[10:]) + 0.7) / (ys[-1] + 1.4))) / H, "high $f_2$",
         rotation=90, ha="left", va="center", color=COL["high"], fontsize=8, fontweight="bold")
# legend
axA.plot([], [], "o", ms=4.2, mfc="white", mec=MUTED, mew=0.9, ls="none", label="open: tertiles of $f_2$ (as in Fig 7)")
axA.plot([], [], "o", ms=4.2, color=MUTED, mec="white", ls="none", label="filled: tertiles of $f_2$ within deciles of mean expression")
axA.legend(loc="upper left", bbox_to_anchor=(-1.55, -0.135), frameon=False, fontsize=7.5, ncol=2,
           handletextpad=0.3, columnspacing=1.2, borderaxespad=0)
fig.text(0.005, 0.985, "A", fontsize=12, fontweight="bold", va="top")

# ---------------- B: significant terms per group and tertile, before and after matching
x0 = 4.62
axB = fig.add_axes([x0 / W, 2.75 / H, 1.6 / W, 1.65 / H])
axC = fig.add_axes([x0 / W, 0.55 / H, 1.6 / W, 1.45 / H])
rng = np.random.default_rng(1)
for ax, data, ylab, logy in [(axB, cnt, "significant GO terms\nper group", False),
                             (axC, mean, "median mean UMI count\nper group", True)]:
    for k, t in enumerate(T):
        for j, mode in enumerate(["f2", "decile"]):
            xx = k * 2.6 + j
            v = data[mode][t].to_numpy(float)
            jit = rng.uniform(-0.18, 0.18, len(v))
            if mode == "f2":
                ax.scatter(xx + jit, v, s=7, facecolors="white", edgecolors=COL[t], linewidths=0.6, zorder=2)
            else:
                ax.scatter(xx + jit, v, s=7, color=COL[t], edgecolors="white", linewidths=0.3, zorder=2)
            med = np.median(v)
            ax.plot([xx - 0.32, xx + 0.32], [med, med], color=INK, lw=1.1, zorder=3)
    ax.set_xticks([0.5, 3.1, 5.7], T)
    ax.set_xlim(-0.6, 6.85)
    ax.set_ylabel(ylab, fontsize=8)
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    if logy:
        ax.set_yscale("log")
        ax.set_yticks([2, 5, 10, 20], ["2", "5", "10", "20"])
        ax.minorticks_off()
axB.set_xlabel("$f_2$ tertile", fontsize=8)
axC.set_xlabel("$f_2$ tertile", fontsize=8)
fig.text(x0 / W - 0.075, 0.985, "B", fontsize=12, fontweight="bold", va="top")
fig.text(x0 / W - 0.075, 2.17 / H, "C", fontsize=12, fontweight="bold", va="top")
fig.savefig("fig_GO_expression_control.pdf", bbox_inches="tight", pad_inches=0.03)
fig.savefig("fig_GO_expression_control.png", dpi=200, bbox_inches="tight", pad_inches=0.03)
for mode in ["f2", "decile"]:
    print(mode, "median sig", cnt[mode].median().to_dict(), "median mean", mean[mode].median().round(2).to_dict())
