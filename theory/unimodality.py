#!/usr/bin/env python3
"""
unimodality.py -- S1 Text, Sections S4 and S5, and S1 and S2 Figs: the maximum of f2 in beta (at fixed alpha,
gamma) and in alpha (at fixed beta, gamma) is unique.

With g = log f2, the existence proofs leave one statement to check numerically (the Claim): at every zero of g'
the second derivative g'' is negative. g' and g'' are evaluated in 60-digit arithmetic (mpmath), because in double
precision N''/N and N'^2/N^2 are large and nearly equal at small alpha and cancel badly.

Grid check (as in S1 Text): a logarithmic 30 x 30 grid with alpha (or beta) in [5e-4, 1.2e3] and
gamma in [1e-3, 3e5]; beta (or alpha) is scanned over [1e-8, 1e5] at 600 logarithmically spaced points, every
sign change of g' is located by bisection, and g'' is evaluated there. The script reports how many sign changes
each grid point has, the largest g'' at a zero, and the range of the maximiser.

Usage:  python unimodality.py            -> FigS1.pdf, FigS2.pdf (and .png), grid summary printed (about 3 min)
        python unimodality.py --figs     -> figures only (seconds)
The grid summary is in unimodality_check.txt; it gives the numbers quoted in S1 Text: largest g''(beta*) -4.98e-2
with beta* between 9.2e-3 and 3.3, and largest g''(alpha*) -8.95e-1 with alpha* between 5.0e-4 and 0.88.
"""
import sys, time
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 60
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "mathtext.fontset": "dejavusans", "pdf.fonttype": 42})


# ---------- f2 (Eq 12) and the derivatives of g = log f2 (S1 Text, Sections S4 and S5) ----------
def f2(a, b, g):
    a, b, g = mp.mpf(a), mp.mpf(b), mp.mpf(g)
    u, v, E = mp.expm1(a), mp.expm1(b), mp.expm1(a + b)
    N = (a + b) * u * v - a * b * (u + v)
    P = a * a * (b + 1) + a * b * (b * g + b + 2) + b * b
    return g * (a + b) * N / (a * E * P)


def derivs_beta(a, g, b):
    """g'(beta) and g''(beta) at fixed alpha, gamma."""
    a, g, b = mp.mpf(a), mp.mpf(g), mp.mpf(b)
    A = mp.expm1(a) - a
    B = a * mp.expm1(a)
    eb = mp.exp(b)
    N = (A * b + B) * eb - (A + B) * b - B
    N1 = (A * b + A + B) * eb - (A + B)
    N2 = (A * b + 2 * A + B) * eb
    c2, c1, c0 = a * (g + 1) + 1, a * a + 2 * a, a * a
    P, P1, P2 = c2 * b * b + c1 * b + c0, 2 * c2 * b + c1, 2 * c2
    E = mp.expm1(a + b)
    gp = 1 / (a + b) + N1 / N - (E + 1) / E - P1 / P
    gpp = -1 / (a + b) ** 2 + (N2 / N - (N1 / N) ** 2) + (E + 1) / E ** 2 - (P2 / P - (P1 / P) ** 2)
    return gp, gpp


def derivs_alpha(b, g, a):
    """g'(alpha) and g''(alpha) at fixed beta, gamma (the extra -1/alpha comes from the prefactor gamma/alpha)."""
    b, g, a = mp.mpf(b), mp.mpf(g), mp.mpf(a)
    A = mp.expm1(b) - b
    B = b * mp.expm1(b)
    ea = mp.exp(a)
    N = (A * a + B) * ea - (A + B) * a - B
    N1 = (A * a + A + B) * ea - (A + B)
    N2 = (A * a + 2 * A + B) * ea
    c2, c1, c0 = b + 1, b * (b * g + b + 2), b * b
    P, P1, P2 = c2 * a * a + c1 * a + c0, 2 * c2 * a + c1, 2 * c2
    E = mp.expm1(a + b)
    gp = 1 / (a + b) + N1 / N - 1 / a - (E + 1) / E - P1 / P
    gpp = -1 / (a + b) ** 2 + (N2 / N - (N1 / N) ** 2) + 1 / a ** 2 + (E + 1) / E ** 2 - (P2 / P - (P1 / P) ** 2)
    return gp, gpp


def zeros(fun, x, nbisect=90):
    """All sign changes of g' on the grid x (log-spaced), refined by bisection in log x; returns [(x*, g''(x*))]."""
    vals = [fun(xi)[0] for xi in x]
    out = []
    for k in range(len(x) - 1):
        if (vals[k] > 0) != (vals[k + 1] > 0):
            lo, hi = mp.log(x[k]), mp.log(x[k + 1])
            slo = vals[k] > 0
            for _ in range(nbisect):
                mid = (lo + hi) / 2
                if (fun(mp.exp(mid))[0] > 0) == slo:
                    lo = mid
                else:
                    hi = mid
            xs = mp.exp((lo + hi) / 2)
            out.append((xs, fun(xs)[1]))
    return out, vals


def grid_check(which):
    fixed = [mp.mpf(v) for v in np.logspace(np.log10(5e-4), np.log10(1.2e3), 30)]
    gammas = [mp.mpf(v) for v in np.logspace(-3, np.log10(3e5), 30)]
    scan = [mp.mpf(v) for v in np.logspace(-8, 5, 600)]
    deriv = derivs_beta if which == "beta" else derivs_alpha
    nzeros, gpps, xstar, first_pos, last_neg = [], [], [], 0, 0
    t0 = time.time()
    for i, c in enumerate(fixed):
        for g in gammas:
            z, vals = zeros(lambda x: deriv(c, g, x), scan)
            nzeros.append(len(z))
            first_pos += vals[0] > 0
            last_neg += vals[-1] < 0
            for xs, gpp in z:
                gpps.append(gpp); xstar.append(xs)
        print(f"  {which}: {i + 1}/30 rows of the grid [{time.time() - t0:.0f} s]", flush=True)
    other = "alpha" if which == "beta" else "beta"
    print(f"scan in {which} ({other} and gamma on the 30 x 30 grid, {which} in [1e-8, 1e5] at 600 points):")
    print(f"  g' > 0 at the smallest {which}: {first_pos}/900, g' < 0 at the largest: {last_neg}/900")
    print(f"  sign changes per grid point: {dict((int(k), int(v)) for k, v in zip(*np.unique(nzeros, return_counts=True)))}")
    print(f"  largest g'' at a zero: {mp.nstr(max(gpps), 4)}; all negative: {all(x < 0 for x in gpps)}")
    print(f"  maximiser {which}* between {mp.nstr(min(xstar), 3)} and {mp.nstr(max(xstar), 3)}")


SETS_BETA = [(0.3, 2), (1, 1), (3, 0.2), (0.2, 8), (8, 0.05), (1, 1e3), (0.01, 1e5)]      # (alpha, gamma), S1 Fig
SETS_ALPHA = [(2, 2), (1, 1), (0.2, 0.2), (8, 0.5), (0.3, 8), (1, 1e3), (1, 1e5)]        # (beta, gamma), S2 Fig


def figure(which, fname):
    sets = SETS_BETA if which == "beta" else SETS_ALPHA
    lo = -5 if which == "beta" else -6
    x = np.logspace(lo, 2, 400)
    deriv = derivs_beta if which == "beta" else derivs_alpha
    cols = plt.get_cmap("viridis")(np.linspace(0.08, 0.88, len(sets)))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.3, 2.75))
    sym = r"\beta" if which == "beta" else r"\alpha"
    for (c, g), col in zip(sets, cols):
        if which == "beta":
            fx = np.array([float(f2(c, xi, g)) for xi in x])
        else:
            fx = np.array([float(f2(xi, c, g)) for xi in x])
        gp = np.array([float(deriv(c, g, xi)[0]) for xi in x])
        z, _ = zeros(lambda v: deriv(c, g, v), [mp.mpf(v) for v in x])
        xs = float(z[0][0])
        fs = float(f2(c, xs, g)) if which == "beta" else float(f2(xs, c, g))
        other = r"\alpha" if which == "beta" else r"\beta"
        gl = f"10^{{{int(round(np.log10(g)))}}}" if g >= 1e3 else f"{g:g}"
        lab = rf"${other} = {c:g},\ \gamma = {gl}$"
        ax1.plot(x, fx / fs, color=col, lw=1.3, label=lab)
        ax1.plot([xs], [1.0], "o", ms=4, mfc=col, mec="k", mew=0.6)
        ax2.plot(x, gp, color=col, lw=1.3)
        ax2.plot([xs], [0.0], "o", ms=4, mfc=col, mec="k", mew=0.6)
    lab_x = r"$\beta = T_{\rm off}/T_M$" if which == "beta" else r"$\alpha = T_{\rm on}/T_M$"
    for ax in (ax1, ax2):
        ax.set_xscale("log"); ax.set_xlabel(lab_x)
        ax.set_xticks(10.0 ** np.arange(lo, 3))
    ax1.set_ylim(0, 1.05)
    ax1.set_ylabel(rf"$f_2({sym})/f_2({sym}_*)$")
    ax1.set_title(rf"$f_2$ is unimodal in ${sym}$", fontsize=8.5)
    ax2.axhline(0, color="0.5", lw=0.8, ls="--")
    ax2.set_ylim((-0.3, 1.0) if which == "beta" else (-1.2, 1.2))
    ax2.set_ylabel(rf"$g'({sym}) = d\log f_2/d{sym}$")
    ax2.set_title(r"$g'$ has a single zero", fontsize=8.5)
    for ax, l in zip((ax1, ax2), "AB"):
        ax.text(-0.16, 1.04, l, transform=ax.transAxes, fontsize=11, fontweight="bold")
    fig.legend(*ax1.get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False, fontsize=7.5,
               handlelength=1.6, columnspacing=1.2)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.9, bottom=0.36, wspace=0.32)
    fig.savefig(fname + ".pdf"); fig.savefig(fname + ".png", dpi=200)
    print("wrote", fname + ".pdf")


if __name__ == "__main__":
    figure("beta", "FigS1")
    figure("alpha", "FigS2")
    if "--figs" not in sys.argv:
        grid_check("beta")
        grid_check("alpha")
