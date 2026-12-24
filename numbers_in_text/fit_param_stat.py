#!/usr/bin/env python3
"""
fit_param_stat.py -- the numbers quoted in Results, paragraph 'Stochastic switching
accounts for most of the intrinsic noise of most genes':

  "Over all fitted genes, 98% have alpha <= 1, 90% have beta <= 1 (median beta = 0.26),
   and 96% make more than one transcript per active period (median gamma*alpha = 8).
   ... for more than half of them the fitted alpha sits at the lower bound ...
   the median of f2/f2max is 0.84, and only 35% of genes come within 10% of the ceiling."

and in Methods, the fits that ended at the upper bound of k_eff (log k_eff = 10) and of k_off (log k_off = 7).

Prints them for each atlas separately and for all atlases pooled, so you can see which
set of genes the paper's numbers refer to.

Run from the repository root:   python numbers_in_text/fit_param_stat.py
"""
import glob
import os

import numpy as np
import pandas as pd

ATLASES = {  # estimate folder, capture efficiency p
    "human (TS)": ("Tabula_Sapiens/estimate_TS", 0.20),
    "mouse (TMS, age-pooled)": ("Tabula_Muris_Senis/estimate_TMS_age", 0.15),
    "lemur (TMC)": ("Tabula_Microcebus/estimate_TMC", 0.15),
}


def f2_and_ceiling(a, b, g):
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    P = a ** 2 * (b + 1) + a * b * (b * g + b + 2) + b ** 2
    core = (a + b) * A * B - a * b * (np.exp(-b) * A + np.exp(-a) * B)
    f2 = g * (a + b) / (a * P) * core / C
    f2max = (a + b) * core / (a ** 2 * b ** 2 * C)
    return f2, f2max


def load(folder, p):
    rows = []
    for f in sorted(glob.glob(os.path.join(folder, "mle_sizefactor_estimates_*.csv"))):
        d = pd.read_csv(f)
        d = d[d["Converged"].astype(str).str.lower() == "true"]
        rows.append(pd.DataFrame({"kon": d.k_on_Est, "koff": d.k_off_Est, "keff": d.k_eff_Est,
                                  "p": p, "file": os.path.basename(f)}))
    return pd.concat(rows, ignore_index=True) if rows else None


def summary(d):
    a, b, g = 1 / d.koff.to_numpy(), 1 / d.kon.to_numpy(), (d.keff / d.p).to_numpy()
    f2, f2max = f2_and_ceiling(a, b, g)
    r = f2 / f2max
    return {
        "groups": d["file"].nunique(),
        "genes": len(d),
        "alpha <= 1": f"{100 * np.mean(a <= 1):.1f}%",
        "alpha at lower bound": f"{100 * np.mean(np.log(d.koff) >= 6.99):.1f}%",
        "k_eff at upper bound": f"{int(np.sum(np.log(d.keff) >= 9.99))} ({100 * np.mean(np.log(d.keff) >= 9.99):.1f}%)",
        "beta <= 1": f"{100 * np.mean(b <= 1):.1f}%",
        "median beta": f"{np.median(b):.3g}",
        "burst size > 1": f"{100 * np.mean(g * a > 1):.1f}%",
        "median burst size": f"{np.median(g * a):.3g}",
        "median f2/f2max": f"{np.median(r):.3f}",
        "f2/f2max >= 0.9": f"{100 * np.mean(r >= 0.9):.1f}%",
    }


out, frames = {}, []
for name, (folder, p) in ATLASES.items():
    d = load(folder, p)
    if d is None:
        print(f"[{name}] no files in {folder}: skipped")
        continue
    out[name] = summary(d)
    frames.append(d)
if len(frames) > 1:
    out["all atlases pooled"] = summary(pd.concat(frames, ignore_index=True))
print(pd.DataFrame(out).to_string())
print("\nPaper: alpha<=1 98%, beta<=1 90%, median beta 0.26, burst>1 96%, median burst 8, "
      "f2/f2max 0.84, >=0.9 35%")
print("Methods: k_eff at upper bound 2,119 (2.7%) TS, 548 (2.7%) TMS, 144 (1.3%) TMC; "
      "k_off at upper bound (alpha at lower bound) 56% TS, 53% TMS, 44% TMC")
