"""Assemble S1 Data: fitted parameters and f2 of every gene in every group (TS, TMS, TMC)."""
import glob, os, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bootstrap_parametric"))
from f2lib import f2_from_rates
D = sys.argv[1] if len(sys.argv) > 1 else ".."   # repository root
def san(s): return re.sub(r"[^0-9A-Za-z]+", "_", str(s)).strip("_")
rows = []
# --- table IDs
ts = pd.read_csv(f"{D}/Tabula_Sapiens/analysis_TS/S_table_TS_groups.csv")
ts["group"] = "TS__" + ts.tissue.map(san) + "__" + ts.cell_type.map(san) + "__" + ts.donor
ts = ts.rename(columns={"donor": "individual"})
tms = pd.read_csv(f"{D}/Tabula_Muris_Senis/analysis_TMS/S_table_TMS_groups.csv")
pooled = tms.grouping.str.startswith("mice of one age")
tms["group"] = np.where(pooled, "TMS__" + tms.tissue.map(san) + "__" + tms.cell_type.map(san) + "__" + tms.age_months.astype(str) + "m",
                        "TMS__" + tms.tissue.map(san) + "__" + tms.cell_type.map(san) + "__" + tms.mouse.map(san))
tms["individual"] = np.where(pooled, "pooled: " + tms.mouse.astype(str), tms.mouse)
tms["age"] = tms.age_months
tmc = pd.read_csv(f"{D}/Tabula_Microcebus/analysis_TMC/S_table_TMC_groups.csv")
tmc["group"] = "TMC__" + tmc.tissue.map(san) + "__" + tmc.cell_type.map(san) + "__" + tmc.individual
specs = [("human (Tabula Sapiens)", "S1 Table", ts, "Tabula_Sapiens/estimate_TS", 0.2, "years"),
         ("mouse (Tabula Muris Senis)", "S3 Table", tms, "Tabula_Muris_Senis/estimate_TMS_age", 0.15, "months"),
         ("mouse (Tabula Muris Senis)", "S3 Table", tms, "Tabula_Muris_Senis/estimate_TMS_mouse", 0.15, "months"),
         ("mouse lemur (Tabula Microcebus)", "S5 Table", tmc, "Tabula_Microcebus/estimate_TMC", 0.15, "years")]
out = []
for atlas, table, tab, folder, p, ageunit in specs:
    idmap = tab.set_index("group")
    for f in sorted(glob.glob(f"{D}/{folder}/mle_sizefactor_estimates_*.csv")):
        g = os.path.basename(f)[len("mle_sizefactor_estimates_"):-4]
        if g not in idmap.index:
            sys.exit(f"no table ID for {g}")
        r = idmap.loc[g]
        e = pd.read_csv(f)
        lk = np.log(e[["k_on_Est", "k_off_Est", "k_eff_Est"]].to_numpy())
        flags = []
        for i in range(len(e)):
            fl = []
            for j, (nm, lo, hi) in enumerate([("k_on", -7, 7), ("k_off", -7, 7), ("k_eff", -7, 10)]):
                if lk[i, j] <= lo + 0.01: fl.append(f"{nm} lower")
                if lk[i, j] >= hi - 0.01: fl.append(f"{nm} upper")
            flags.append("; ".join(fl))
        d = pd.DataFrame({
            "atlas": atlas, "table": table, "group_id": r.ID, "group": g, "tissue": str(r.tissue).replace("_", " "),
            "cell_type": r.cell_type, "individual": r.individual, f"age": r.age, "age_unit": ageunit,
            "gene": e.Gene, "mean_umi": e.Mean_Obs, "fano_umi": e.Fano_Obs,
            "k_on": e.k_on_Est, "k_off": e.k_off_Est, "k_eff": e.k_eff_Est,
            "alpha": 1 / e.k_off_Est, "beta": 1 / e.k_on_Est, "p": p, "gamma": e.k_eff_Est / p,
            "f2": f2_from_rates(e.k_on_Est, e.k_off_Est, e.k_eff_Est, p), "fit_at_bound": flags})
        out.append(d)
S = pd.concat(out, ignore_index=True)
# consistency check with the analysis tables
chk = []
for fgz in [f"{D}/Tabula_Sapiens/analysis_TS/TS_gene_f2.csv.gz", f"{D}/Tabula_Muris_Senis/analysis_TMS/TMS_gene_f2.csv.gz", f"{D}/Tabula_Microcebus/analysis_TMC/TMC_gene_f2.csv.gz"]:
    t = pd.read_csv(fgz, usecols=["group", "Gene", "f2"])
    chk.append(t)
C = pd.concat(chk).rename(columns={"Gene": "gene", "f2": "f2_tab"})
M = S.merge(C, on=["group", "gene"], how="left")
print("rows:", len(S), " groups:", S.group.nunique(), " max |f2 - analysis table|:", np.nanmax(np.abs(M.f2 - M.f2_tab)),
      " unmatched:", M.f2_tab.isna().sum())
print(S.groupby("atlas").size())
S.to_csv("S1_Data.csv.gz", index=False, float_format="%.6g")
with open("S1_Data_README.txt", "w") as fh:
    fh.write("""S1 Data. Fitted parameters and f2 for every gene in every group.
One row per gene and group (129,507 rows: 79,356 Tabula Sapiens, 39,243 Tabula Muris Senis in 36 age-pooled and
30 single-mouse groups, 10,908 Tabula Microcebus). Four age-pooled Tabula Muris Senis groups contain a single mouse
and are identical to single-mouse groups (G1 = G37, G28 = G58, G31 = G59, G35 = G64); both copies are listed.
Columns
  atlas, table      atlas and the supporting table that lists the group (S1, S3 or S5 Table)
  group_id, group   group ID as in that table (G1, ...) and the internal group name
  tissue, cell_type, individual, age, age_unit   as in the table ('pooled: ...' lists the mice of an age-pooled group)
  gene              gene symbol (mouse lemur: annotated symbol or LOC identifier)
  mean_umi, fano_umi   mean and Fano factor of the raw UMI counts of the gene over the cells of the group
  k_on, k_off, k_eff   maximum-likelihood rates in units of the mRNA degradation rate (Eq 17; k_eff = p*rho*T_M)
  alpha, beta       scaled active and inactive durations, 1/k_off and 1/k_on
  p, gamma          assumed capture efficiency and gamma = k_eff/p
  f2                switching-noise fraction, Eq 12 (computed as Eq 21)
  fit_at_bound      parameters that ended within 0.01 (log scale) of the bounds log k_on, log k_off in [-7, 7],
                    log k_eff in [-7, 10]; empty if none
""")
