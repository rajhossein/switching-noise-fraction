"""Groups in which each term of S10 Fig is significant in its own tertile, for the three tertile definitions.
Run in the folder holding out/ (written by go_expr_control.py). usage: python compare_terms.py <go_tertile_enrichment.py>"""
import pandas as pd, numpy as np, importlib.util, sys
spec = importlib.util.spec_from_file_location("gte", sys.argv[1] if len(sys.argv) > 1 else "../go_tertile_enrichment.py"); gte = importlib.util.module_from_spec(spec); spec.loader.exec_module(gte)
LOW = ["proteasome-mediated ubiquitin-dependent protein catabolic process","ATP biosynthetic process","Golgi vesicle transport",
       "mitochondrial gene expression","vesicle organization","spliceosomal snRNP assembly","DNA repair","intracellular transport",
       "mRNA processing","viral gene expression"]
HIGH = ["cytoplasmic translation","response to steroid hormone","response to abiotic stimulus","regulation of cell migration",
        "response to reactive oxygen species","tissue development","negative regulation of cell population proliferation",
        "positive regulation of cell population proliferation","negative regulation of programmed cell death","anatomical structure morphogenesis"]
res = {}
for mode in ["f2","decile","resid"]:
    t = pd.read_csv(f"out/go_{mode}.csv.gz")
    s = t[t.significant].groupby(["name","tertile"]).size().unstack(fill_value=0).reindex(columns=["low","mid","high"], fill_value=0)
    o = t[t.significant].groupby(["name","tertile"])["OR"].median().unstack()
    res[mode] = (s, o)
rows = []
for direction, lst in [("low", LOW), ("high", HIGH)]:
    for nm in lst:
        r = {"term": nm, "tertile": direction}
        for mode in ["f2","decile","resid"]:
            s, o = res[mode]
            r[f"{mode}_n"] = int(s.loc[nm, direction]) if nm in s.index else 0
            other = [x for x in ["low","mid","high"] if x != direction]
            r[f"{mode}_other_max"] = int(s.loc[nm, other].max()) if nm in s.index else 0
            r[f"{mode}_OR"] = round(float(o.loc[nm, direction]), 1) if (nm in o.index and not np.isnan(o.loc[nm, direction])) else np.nan
        rows.append(r)
tab = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(tab.to_string(index=False))
tab.to_csv("term_comparison.csv", index=False)
# overall: fraction of original significant (group,term,tertile) also significant in decile mode
a = pd.read_csv("out/go_f2.csv.gz"); b = pd.read_csv("out/go_decile.csv.gz")
key = ["group","tertile","term"]
A = set(map(tuple, a[a.significant & a.specific][key].values)); B = set(map(tuple, b[b.significant & b.specific][key].values))
for tn in ["low","high"]:
    At = {x for x in A if x[1]==tn}; Bt = {x for x in B if x[1]==tn}
    print(tn, "orig", len(At), "decile", len(Bt), "overlap", len(At & Bt), f"{len(At&Bt)/len(At):.2f} of orig")
