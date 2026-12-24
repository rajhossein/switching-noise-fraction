#!/usr/bin/env python3
"""
check.py -- kinetic parameters of the low / mid / high f2 tertiles in the
Tabula Sapiens groups used for the GO analysis (groups with >= 800 fitted genes).

Checks the Discussion sentences about low-f2 genes:
  "their promoters are still active only about 2% of the time"
  "they fire more often (median beta 0.15 against 0.40) and make much smaller bursts
   (median gamma*alpha about 2 against 22 transcripts), and they have lower mean counts
   (2.7 against 10.6 UMIs per cell)"
and whether "transcribed in bursts" is a fair replacement for the 2% sentence.

Uses load_group / group_id from main_figure_TS.py (put both scripts in the same folder), so genes,
convergence filter and f2 are exactly those of the main analysis. Tertiles are formed as in the
GO analysis: all fitted genes of a group ranked by f2 and split into three equal parts
(to within one gene).

Per gene:
  beta            = 1/k_on                       (identified)
  burst size      = gamma*alpha = k_eff/(p k_off) (identified)
  mean UMI        = Mean_Obs
  Fano (UMI)      = 1 + p (F - 1), F the telegraph Fano factor of transcripts from the fit
                    (does not include size-factor variation); observed Var/Mean as well if the
                    estimate files have a Var_Obs column
  alpha at bound  = log k_off within 0.01 of its upper bound (alpha not identified)
  active fraction = alpha/(alpha+beta), reported separately for genes with and without
                    alpha at the bound: for the former it is set by the bound, not the data

Writes (in --outdir, default analysis_TS_tertiles/)
  tertile_by_group.csv       one row per group and tertile
  tertile_summary.csv        median over groups and pooled-gene median, per tertile
  fig_tertile_params.png     per-group medians / fractions by tertile
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main_figure_TS as A        # main_figure_TS.py, in this folder

TERT = ["low", "mid", "high"]
TCOL = {"low": "#2a78d6", "mid": "#7b5fc7", "high": "#eb6834"}
LOG_KOFF_MAX = A.HI[1]          # upper bound on log k_off (alpha lower bound = e^-7)
TOL = 0.01


def tertile_labels(f2):
    """rank by f2 and split into three equal parts (to within one gene)"""
    order = np.argsort(f2, kind="stable")
    lab = np.empty(len(f2), dtype=object)
    for t, idx in zip(TERT, np.array_split(order, 3)):
        lab[idx] = t
    return lab


def load(path, p):
    d, _ = A.load_group(path, p, drop_bound=False)
    raw = pd.read_csv(path).drop_duplicates("Gene")
    if "Var_Obs" in raw.columns:
        d = d.merge(raw[["Gene", "Var_Obs"]], on="Gene", how="left")
    a, b, g = d.alpha.values, d.beta.values, d.gamma.values
    F_tx = 1 + g * a * b**2 / ((a + b) * (a + b + a * b))
    d["burst"] = g * a
    d["fano_umi"] = 1 + p * (F_tx - 1)
    if "Var_Obs" in d.columns:
        d["fano_obs"] = d.Var_Obs / d.Mean_Obs
    d["alpha_at_bound"] = np.log(1 / a) > LOG_KOFF_MAX - TOL
    d["active"] = a / (a + b)
    d["tertile"] = tertile_labels(d.f2.values)
    return d


def summarise(d):
    nb = d[~d.alpha_at_bound]
    out = dict(n=len(d),
               beta=d.beta.median(),
               burst=d.burst.median(),
               mean_umi=d.Mean_Obs.median(),
               fano_umi=d.fano_umi.median(),
               frac_alpha_at_bound=d.alpha_at_bound.mean(),
               frac_burst_gt1=(d.burst > 1).mean(),
               frac_near_poisson=(d.fano_umi < 1.2).mean(),
               active_all=d.active.median(),
               active_not_at_bound=nb.active.median() if len(nb) else np.nan,
               n_not_at_bound=len(nb))
    if "fano_obs" in d.columns:
        out["fano_obs"] = d.fano_obs.median()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--estimates", default="estimate_TS")
    ap.add_argument("--groups", default="selected_groups.csv")
    ap.add_argument("--p", type=float, default=0.2)
    ap.add_argument("--min-genes", type=int, default=800)
    ap.add_argument("--outdir", default="analysis_TS_tertiles")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    G = pd.read_csv(a.groups)
    G["group"] = [A.group_id(r) for r in G.itertuples()]
    rows, pooled = [], []
    for r in G.itertuples():
        f = os.path.join(a.estimates, f"mle_sizefactor_estimates_{r.group}.csv")
        if not os.path.exists(f):
            continue
        d = load(f, a.p)
        if len(d) < a.min_genes:
            continue
        pooled.append(d.assign(group=r.group))
        for t in TERT:
            rows.append(dict(group=r.group, compartment=r.compartment, tertile=t,
                             **summarise(d[d.tertile == t])))
    T = pd.DataFrame(rows)
    if T.empty:
        print("no groups with enough genes")
        return
    T.to_csv(f"{a.outdir}/tertile_by_group.csv", index=False)
    Lg = pd.concat(pooled)
    ngroups = T.group.nunique()
    print(f"groups with >= {a.min_genes} fitted genes: {ngroups}   (manuscript: 40)")

    cols = [c for c in T.columns if c not in ("group", "compartment", "tertile", "n")]
    summ = []
    for t in TERT:
        s = {"tertile": t, "how": "median over groups"}
        s.update(T[T.tertile == t][cols].median().to_dict())
        summ.append(s)
        s = {"tertile": t, "how": "pooled genes"}
        s.update(summarise(Lg[Lg.tertile == t]))
        summ.append(s)
    S = pd.DataFrame(summ)
    S.to_csv(f"{a.outdir}/tertile_summary.csv", index=False)

    with pd.option_context("display.width", 200, "display.float_format", "{:.3g}".format):
        print(S.drop(columns=[c for c in ("n", "n_not_at_bound") if c in S]).to_string(index=False))

    def get(col, t, how="median over groups"):
        return S.loc[(S.tertile == t) & (S.how == how), col].iloc[0]

    print("\n---------- against the Discussion ----------")
    for col, lab, ms in [("beta", "median beta", "0.15 vs 0.40"),
                         ("burst", "median burst size gamma*alpha", "2 vs 22"),
                         ("mean_umi", "median mean UMI", "2.7 vs 10.6")]:
        print(f"{lab:32s} low {get(col, 'low'):.3g}  high {get(col, 'high'):.3g}"
              f"   (pooled: {get(col, 'low', 'pooled genes'):.3g} vs {get(col, 'high', 'pooled genes'):.3g})"
              f"   manuscript {ms}")
    print(f"\nactive fraction alpha/(alpha+beta), low tertile ('about 2%'):")
    print(f"  all genes                 {100 * get('active_all', 'low'):.2g}%")
    print(f"  genes with alpha at bound {100 * get('frac_alpha_at_bound', 'low'):.0f}% of the tertile; "
          f"for them the active fraction is set by the bound e^-7")
    print(f"  genes not at the bound    {100 * get('active_not_at_bound', 'low'):.2g}%")
    print(f"\n'transcribed in bursts' (low tertile, median over groups):")
    print(f"  burst size > 1 transcript   {100 * get('frac_burst_gt1', 'low'):.0f}% of genes")
    print(f"  UMI Fano < 1.2 (~Poisson)   {100 * get('frac_near_poisson', 'low'):.0f}% of genes")
    if "fano_obs" in S.columns:
        print(f"  observed UMI Fano, median   {get('fano_obs', 'low'):.3g}")

    # ---------- figure: per-group medians / fractions by tertile ----------
    panels = [("beta", r"median $\beta = T_\mathrm{off}/T_\mathrm{M}$", True),
              ("burst", r"median burst size $\gamma\alpha$", True),
              ("mean_umi", "median mean UMI per cell", True),
              ("fano_umi", "median Fano factor (UMI, fitted)", True),
              ("frac_alpha_at_bound", r"fraction of genes with $\alpha$ at bound", False),
              ("active_not_at_bound", "median active fraction\n(genes not at the bound)", True)]
    fig, axs = plt.subplots(2, 3, figsize=(9.5, 5.6), layout="constrained")
    rng = np.random.default_rng(0)
    for ax, (col, lab, logy) in zip(axs.flat, panels):
        data = [T.loc[T.tertile == t, col].dropna().values for t in TERT]
        bp = ax.boxplot(data, positions=range(3), widths=0.55, patch_artist=True, **A.box_kw())
        for b, t in zip(bp["boxes"], TERT):
            b.set_facecolor(TCOL[t]); b.set_edgecolor(TCOL[t]); b.set_alpha(0.8)
        for i, dat in enumerate(data):
            ax.plot(i + rng.uniform(-0.12, 0.12, len(dat)), dat, "o", ms=2.5, color=A.INK,
                    alpha=0.4, mec="none")
        ax.set_xticks(range(3), [f"{t}\n$f_2$" for t in TERT])
        ax.set_title(lab, fontsize=9, color=A.INK)
        if logy:
            ax.set_yscale("log")
        ax.grid(axis="y", color=A.GRID, lw=0.6)
    fig.suptitle(f"Kinetic parameters by $f_2$ tertile ({ngroups} Tabula Sapiens groups, "
                 f"one point per group)", fontsize=10)
    fig.savefig(f"{a.outdir}/fig_tertile_params.png")
    plt.close(fig)
    print(f"\nwrote tables and figure to {a.outdir}/")


if __name__ == "__main__":
    main()
