#!/usr/bin/env python3
"""
fig2_phase_diagram.py -- Fig 2: the switching-noise fraction f_N over the (alpha, beta) plane.

f_N = 1 - sigma_D^2 / sigma_N^2 from the closed forms of the main text:
  sigma_N^2 = mu + mu^2 [ (alpha+beta) / (alpha + 1 - Pi_N) - 1 ],  Pi_N = (1 + beta/(N-1))^-(N-1)   (Eq 4,
              inactive period split into N-1 steps of equal mean)
  sigma_D^2 = mu + gamma^2 [ alpha beta E - (alpha+beta) u v ] / [ (alpha+beta)^2 E ]                  (Eq 10)
  with mu = gamma alpha / (alpha+beta), u = e^alpha - 1, v = e^beta - 1, E = e^(alpha+beta) - 1.
Columns gamma = 10, 20, 50; rows N = 2, 3, 10; red contour f_N = 0.5.

Usage:  python fig2_phase_diagram.py      -> figure2.pdf, figure2.png and a summary of each panel
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "mathtext.fontset": "dejavusans", "pdf.fonttype": 42})

GAMMAS = (10.0, 20.0, 50.0)
NS = (2, 3, 10)


def f_N(a, b, g, N):
    mu = g * a / (a + b)
    Pi = (1.0 + b / (N - 1)) ** (-(N - 1))
    varN = mu + mu * mu * ((a + b) / (a + 1.0 - Pi) - 1.0)
    u, v, E = np.expm1(a), np.expm1(b), np.expm1(a + b)
    varD = mu + g * g * (a * b * E - (a + b) * u * v) / ((a + b) ** 2 * E)
    return 1.0 - varD / varN


def main():
    a = np.logspace(-3, 2, 401)
    b = np.logspace(-3, 2, 401)
    A, B = np.meshgrid(a, b)                                   # x = alpha, y = beta
    levels = np.linspace(0, 1, 21)
    cmap = plt.get_cmap("Greens")
    norm = colors.Normalize(0, 1)
    fig, axes = plt.subplots(3, 3, figsize=(7.0, 6.4), sharex=True, sharey=True)
    print(f"{'N':>3} {'gamma':>6} {'max f_N':>8} {'at alpha':>9} {'at beta':>8}  f_N = 0.5 reached")
    for i, N in enumerate(NS):
        for j, g in enumerate(GAMMAS):
            ax = axes[i, j]
            F = f_N(A, B, g, N)
            ax.contourf(A, B, F, levels=levels, cmap=cmap, norm=norm)
            ax.contour(A, B, F, levels=levels[1:-1], colors="k", linewidths=0.35)
            if F.max() > 0.5:
                ax.contour(A, B, F, levels=[0.5], colors="#d62728", linewidths=1.4)
            k = np.unravel_index(np.argmax(F), F.shape)
            print(f"{N:>3} {g:>6g} {F.max():8.3f} {A[k]:9.3f} {B[k]:8.3f}  {'yes' if F.max() > 0.5 else 'no'}")
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xlim(1e-3, 1e2); ax.set_ylim(1e-3, 1e2)
            ax.set_xticks([1e-3, 1e-2, 1e-1, 1, 1e1, 1e2]); ax.set_yticks([1e-3, 1e-2, 1e-1, 1, 1e1, 1e2])
            ax.text(-0.12, 1.05, "ABCDEFGHI"[3 * i + j], transform=ax.transAxes, fontsize=11, fontweight="bold")
            if i == 0:
                ax.set_title(rf"$\gamma = {g:g}$", fontsize=8.5)
            if j == 2:
                ax.text(1.04, 0.5, f"N = {N}", transform=ax.transAxes, rotation=270, va="center", ha="left", fontsize=8.5)
            if i == 2:
                ax.set_xlabel(r"$\alpha = T_{\rm on}/T_M$")
            if j == 0:
                ax.set_ylabel(r"$\beta = T_{\rm off}/T_M$")
    fig.subplots_adjust(left=0.09, right=0.84, bottom=0.08, top=0.95, wspace=0.26, hspace=0.2)
    cax = fig.add_axes([0.89, 0.3, 0.018, 0.4])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, cax=cax, ticks=np.linspace(0, 1, 6))
    cb.ax.axhline(0.5, color="#d62728", lw=2)
    cb.set_label(r"$f_N = 1 - \sigma_D^2/\sigma_N^2$")
    fig.savefig("figure2.pdf")
    fig.savefig("figure2.png", dpi=200)
    print("wrote figure2.pdf, figure2.png")


if __name__ == "__main__":
    main()
