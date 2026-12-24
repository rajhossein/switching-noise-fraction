"""Parametric bootstrap of f2 for Tabula Sapiens groups (no raw counts needed).
For replicate b of a group: simulate every fitted gene from its fitted (kon, koff, keff) in the group's own cells,
each cell keeping its real size factor; apply the same expression filter (mean >= 2); refit with pbfit (same
likelihood, bounds, starts and Nelder-Mead as mle_telegraph_batch.jl); and compute f2 at p = 0.2.
Each replicate is written to pboot/<group>__bNNN.csv. Replicates already there are skipped, so a run that stopped
can simply be started again.

Usage, in this folder, after  gcc -O3 -fopenmp -o pbfit pbfit.c -lm :
    python run_pboot.py 50                              # G19 and G20, replicates 1-50
    python run_pboot.py 50 --groups NAME [NAME ...]     # other groups, named as in Tabula_Sapiens/estimate_TS
                                                        # (the paper also has TS__Lung__macrophage__TSP1, G39)
    python run_pboot.py --groups NAME --rep 7           # one replicate of one group (one task of an array job)
pbfit uses $NSLOTS threads under Grid Engine, else $PBFIT_THREADS, else 2.
Needs Tabula_Sapiens/selected_groups.csv, Tabula_Sapiens/estimate_TS/ and Tabula_Sapiens/Tabula_Sapiens_metadata.csv
below $DATA_ROOT (default: .., the repository root). On Eddie, see run_pboot_eddie.sh."""
import os, re, sys, argparse, subprocess, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from sim_group import size_factors, write_bin
from f2lib import f2_from_rates

D = os.environ.get("DATA_ROOT", "..")
G19 = "TS__Blood__cd4_positive_alpha_beta_t_cell__TSP1"
G20 = "TS__Blood__cd4_positive_alpha_beta_t_cell__TSP2"


def sanitize(s):                                    # as in fitting/Tabula_Sapiens/tabula_extract.py
    return re.sub(r"[^0-9A-Za-z]+", "_", str(s)).strip("_") or "NA"


def group_table():
    """Tissue, donor, cell type, cell count and seed index of every group in selected_groups.csv, by group name.
    Replicate b of a group uses the seed 1_000_003 * (index + 1) + b, so its counts do not depend on which other
    groups are run. G19 and G20 keep the indices 0 and 1 of the stored replicates; the others take 100 + their row."""
    sel = pd.read_csv(f"{D}/Tabula_Sapiens/selected_groups.csv")
    T = {f"TS__{sanitize(r.tissue)}__{sanitize(r.cell_type)}__{sanitize(r.donor)}":
         [r.tissue, r.donor, r.cell_type, int(r.n_cells), 100 + i] for i, r in enumerate(sel.itertuples())}
    T[G19][4], T[G20][4] = 0, 1
    return T


ap = argparse.ArgumentParser(description="parametric bootstrap of f2 for Tabula Sapiens groups")
ap.add_argument("B", nargs="?", type=int, default=50, help="replicates 1..B (default 50)")
ap.add_argument("--groups", nargs="+", default=[G19, G20], help="group names (default: G19 and G20)")
ap.add_argument("--rep", type=int, help="run only this replicate (one task of an array job)")
a = ap.parse_args()

T = group_table()
unknown = [g for g in a.groups if g not in T]
if unknown:
    sys.exit(f"not in {D}/Tabula_Sapiens/selected_groups.csv: {', '.join(unknown)}")
threads = os.environ.get("NSLOTS") or os.environ.get("PBFIT_THREADS") or "2"
meta = pd.read_csv(f"{D}/Tabula_Sapiens/Tabula_Sapiens_metadata.csv", low_memory=False,
                   usecols=["organ_tissue", "method", "donor", "cell_ontology_class", "n_counts_UMIs"])
os.makedirs("pboot", exist_ok=True)
for b in ([a.rep] if a.rep else range(1, a.B + 1)):
    for gname in a.groups:
        tis, don, ct, n_cells, si = T[gname]
        out = f"pboot/{gname}__b{b:03d}.csv"
        if os.path.exists(out):
            continue
        s = size_factors(tis, don, ct, meta)
        if len(s) != n_cells:
            sys.exit(f"{gname}: {len(s)} cells in the metadata, but {n_cells} in selected_groups.csv")
        e = pd.read_csv(f"{D}/Tabula_Sapiens/estimate_TS/mle_sizefactor_estimates_{gname}.csv")
        rng = np.random.default_rng(1_000_003 * (si + 1) + b)
        X = rng.beta(e.k_on_Est.to_numpy()[:, None], e.k_off_Est.to_numpy()[:, None], size=(len(e), len(s)))
        Y = rng.poisson(e.k_eff_Est.to_numpy()[:, None] * s[None, :] * X)
        m = Y.mean(1)
        keep = m >= 2.0
        tmp = f"pboot/tmp_{gname}__b{b:03d}.bin"     # one file per task, so array tasks never share one
        write_bin(tmp, s, Y[keep])
        subprocess.run([os.path.join(HERE, "pbfit"), tmp, tmp + ".txt", threads], check=True)
        r = np.loadtxt(tmp + ".txt", ndmin=2)
        df = pd.DataFrame({"group": gname, "b": b, "Gene": e.Gene.to_numpy()[keep], "mean_sim": m[keep],
                           "kon": r[:, 0], "koff": r[:, 1], "keff": r[:, 2], "nll": r[:, 3], "conv": r[:, 4].astype(int)})
        df["f2"] = f2_from_rates(df.kon, df.koff, df.keff, 0.2)
        df.to_csv(out + ".part", index=False)
        os.replace(out + ".part", out)
        for f in (tmp, tmp + ".txt"):
            os.remove(f)
        print(f"b={b} {gname}: {len(s)} cells, {keep.sum()}/{len(e)} genes pass the filter", flush=True)
print("done")
