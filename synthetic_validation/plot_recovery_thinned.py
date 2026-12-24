#!/usr/bin/env python3
"""
plot_recovery_thinned.py — true vs MLE-estimated telegraph parameters for the
thinned synthetic data from generate_telegraph_synthetic_thinned.jl, fitted
with mle_telegraph_batch.jl.

Notation follows the main text: rates in units of 1/T_M, gamma = rho T_M
(the simulation's k_True), k_eff = p gamma, burst size gamma/k_off, mean mu,
Fano factor F.

  true        computed from the simulation parameters     (x-axis)
  estimated   computed from the MLE fit                   (y-axis)
  All quantities are before capture: the MLE estimates k_on, k_off and
  k_eff = p gamma, and estimates are converted with the known p:
      gamma = k_eff / p,   burst = BurstSize_Obs / p,   mu = Mean_Pred / p,
      F = 1 + (Fano_Pred - 1) / p,   f2 = f2(k_on, k_off, k_eff / p)
  The MLE column f2_Obs = f2(k_on, k_off, k_eff) is NOT corrected for
  capture; it is not plotted, but its shift from the true f2 is printed.

Points are one colour (no colour bar). Figures carry no titles or statistics (they go in the caption); the numbers
for the caption are printed and written to <FIG_DIR>/stats_<slug>.csv.

Usage:   python plot_recovery_thinned.py                 # all regimes found
         python plot_recovery_thinned.py bursty control  # chosen regimes
Reads:   <ESTIMATE_DIR>/mle_estimates_synthetic_<regime>.csv
Writes:  <FIG_DIR>/recovery_<slug>.png/.pdf
         <FIG_DIR>/stats_<slug>.csv    (bias and median |error| per panel)
         <FIG_DIR>/summary_<slug>.csv  (median bias/spread per parameter set)
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, LogLocator, FuncFormatter

ESTIMATE_DIR = os.environ.get("TG_ESTIMATE_DIR", "estimate")
FIG_DIR      = os.environ.get("TG_FIG_DIR", "figures")
REGIMES      = sys.argv[1:] or ["bursty", "nonbursty", "control"]
os.makedirs(FIG_DIR, exist_ok=True)

# internal regime key (file names) -> (display name, output slug)
REGIME_INFO = {
    "bursty":    ("Bursty",                 "bursty"),
    "nonbursty": ("Fast switching",         "fast_switching"),
    "control":   ("Intermediate switching", "intermediate_switching"),
}

POINT_COLOR = "#2171b5"

plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7})


# ---------------------------------------------------------------------------
# f2 = 1 - sigma_D^2 / sigma_2^2  (same stable form as f2_telegraph in Julia)
# alpha = 1/k_off, beta = 1/k_on, gamma = rho T_M
# ---------------------------------------------------------------------------
def f2_telegraph(k_on, k_off, gamma):
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        a, b, g = 1.0 / np.asarray(k_off, float), 1.0 / np.asarray(k_on, float), np.asarray(gamma, float)
        s   = a + b
        mu  = g * a / s
        ex2 = mu * g * a * b**2 / (s * (s + a * b))
        u   = np.expm1(a)
        q   = -np.expm1(-b)
        exD = g**2 * (a * b / s**2 - q / (s * (1.0 + q / u)))
        return (ex2 - exD) / (mu + ex2)


def add_columns(df):
    """True values from the simulation parameters, and estimates converted to
    the pre-capture scale, so every panel uses the same scale."""
    p, g, kon, koff = df["p_capture"], df["k_True"], df["k_on_True"], df["k_off_True"]
    s = kon + koff
    # true
    df["gamma_True"] = g
    df["Burst_True"] = g / koff
    df["Mean_True"]  = g * kon / s
    df["Fano_True"]  = 1 + g * koff / (s * (s + 1))
    df["f2_True"]    = f2_telegraph(kon, koff, g)
    # estimated
    df["gamma_Est"]  = df["k_eff_Est"] / p
    df["Burst_Est"]  = df["BurstSize_Obs"] / p
    df["Mean_Est"]   = df["Mean_Pred"] / p
    df["Fano_Est"]   = 1 + (df["Fano_Pred"] - 1) / p
    df["f2_Est"]     = f2_telegraph(df["k_on_Est"], df["k_off_Est"], df["gamma_Est"])
    return df


# (key, true column, estimated column, panel title, log axes?)
PANELS = [
    ("k_on",  "k_on_True",  "k_on_Est",  r"$k_{\mathrm{on}}$",                    True),
    ("k_off", "k_off_True", "k_off_Est", r"$k_{\mathrm{off}}$",                   True),
    ("gamma", "gamma_True", "gamma_Est", r"$\gamma$",                             True),
    ("burst", "Burst_True", "Burst_Est", r"burst size $\gamma/k_{\mathrm{off}}$", True),
    ("mean",  "Mean_True",  "Mean_Est",  r"mean $\mu$",                           True),
    ("fano",  "Fano_True",  "Fano_Est",  r"Fano factor $F$",                      True),
    ("f2",    "f2_True",    "f2_Est",    r"$f_2$",                                False),
]


def _fmt_tick(v, _):
    if v <= 0:
        return ""
    if v >= 1e4 or v < 1e-2:
        e = int(round(np.log10(v)))
        return rf"$10^{{{e}}}$" if np.isclose(v, 10.0**e) else ""
    return f"{v:g}"


def _log_axes(ax, lo, hi):
    decades = np.log10(hi / lo)
    subs = (1, 2, 5) if decades <= 2.2 else (1, 3) if decades <= 3.5 else (1,)
    ax.set_xscale("log"); ax.set_yscale("log")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(LogLocator(base=10, subs=subs))
        axis.set_major_formatter(FuncFormatter(_fmt_tick))
        axis.set_minor_formatter(NullFormatter())


def errors(t, e, log):
    t, e = np.asarray(t, float), np.asarray(e, float)
    ok = np.isfinite(t) & np.isfinite(e) & ((t > 0) & (e > 0) if log else True)
    err = np.log10(e[ok] / t[ok]) if log else e[ok] - t[ok]
    return err, ok


def panel(ax, letter, t, e, title, log):
    _, ok = errors(t, e, log)
    t, e = np.asarray(t, float)[ok], np.asarray(e, float)[ok]
    if log:
        lo, hi = min(t.min(), e.min()) / 1.6, max(t.max(), e.max()) * 1.6
        _log_axes(ax, lo, hi)
    else:
        lo, hi = 0.0, 1.0
    ax.plot([lo, hi], [lo, hi], color="#888888", lw=0.8, ls="--", zorder=1)
    ax.scatter(t, e, color=POINT_COLOR, s=8, alpha=0.6,
               edgecolor="white", linewidth=0.3, zorder=2)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(title, pad=4)
    ax.set_xlabel("true"); ax.set_ylabel("estimated")
    ax.grid(True, which="major", color="#e8e8e8", lw=0.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.text(-0.3, 1.06, letter, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="bottom")


def plot_regime(regime):
    name = f"synthetic_{regime}"
    path = os.path.join(ESTIMATE_DIR, f"mle_estimates_{name}.csv")
    if not os.path.isfile(path):
        print(f"[skip] {path} not found")
        return
    display, slug = REGIME_INFO.get(regime, (regime, regime))

    df = pd.read_csv(path)
    n0 = len(df)
    df = df[np.isfinite(df["k_on_Est"]) & (df["k_on_Est"] > 0)].copy()
    df = add_columns(df)
    p  = df["p_capture"].iloc[0]

    at_bound = ((np.abs(np.log(df["k_on_Est"])) > 6.9) |
                (np.abs(np.log(df["k_off_Est"])) > 6.9) |
                (np.log(df["k_eff_Est"]) > 9.9))
    print(f"\n== {display} ({name}): {len(df)}/{n0} genes usable, "
          f"converged {int(df['Converged'].sum())}, at a parameter bound {int(at_bound.sum())}, p = {p}")

    # ---- figure: 2 x 4 grid, panels A-G, last slot empty ----
    fig, axes = plt.subplots(2, 4, figsize=(10, 5.4))
    for i, (ax, (key, tc, ec, title, log)) in enumerate(zip(axes.ravel(), PANELS)):
        panel(ax, "ABCDEFG"[i], df[tc], df[ec], title, log)
    axes.ravel()[7].axis("off")
    fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.08, wspace=0.55, hspace=0.45)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"recovery_{slug}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"   saved {FIG_DIR}/recovery_{slug}.png/.pdf")

    # ---- numbers for the caption ----
    stats = []
    for key, tc, ec, title, log in PANELS:
        err, ok = errors(df[tc], df[ec], log)
        stats.append({"quantity": key, "unit": "dex" if log else "abs",
                      "bias": round(float(np.median(err)), 3),
                      "median_abs_error": round(float(np.median(np.abs(err))), 3),
                      "n": int(ok.sum())})
    shift = df["f2_Obs"] - df["f2_True"]                     # uncorrected MLE f2
    stats.append({"quantity": "f2_uncorrected_minus_true", "unit": "abs",
                  "bias": round(float(np.median(shift)), 3),
                  "median_abs_error": round(float(np.median(np.abs(shift))), 3),
                  "n": int(np.isfinite(shift).sum())})
    stats = pd.DataFrame(stats)
    stats.to_csv(os.path.join(FIG_DIR, f"stats_{slug}.csv"), index=False)
    print("   bias = median error, error = log10(est/true) [dex] or est - true [abs]")
    print(stats.to_string(index=False))

    # ---- per-parameter-set summary ----
    rows = []
    for (kon, koff, g), grp in df.groupby(["k_on_True", "k_off_True", "gamma_True"]):
        row = {"k_on": kon, "k_off": koff, "gamma": g, "n": len(grp)}
        for key, tc, ec, title, log in PANELS:
            err, _ = errors(grp[tc], grp[ec], log)
            row[f"{key}_bias"] = round(float(np.median(err)), 3)
            row[f"{key}_sd"]   = round(float(np.std(err)), 3)
        rows.append(row)
    pd.DataFrame(rows).to_csv(os.path.join(FIG_DIR, f"summary_{slug}.csv"), index=False)


for r in REGIMES:
    plot_regime(r)

