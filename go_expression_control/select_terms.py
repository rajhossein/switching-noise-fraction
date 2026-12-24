"""Terms chosen by the display rules of Fig 7 / S10 Fig for f2 tertiles and for expression-matched tertiles.
usage: python select_terms.py <go_tertile_enrichment.py> <TS_GO_term_genes.csv.gz>"""
import pandas as pd, numpy as np, importlib.util, sys
spec = importlib.util.spec_from_file_location("gte", sys.argv[1]); gte = importlib.util.module_from_spec(spec); spec.loader.exec_module(gte)
tg = pd.read_csv(sys.argv[2])
term_genes = {t: set(g) for t, g in tg.groupby("term")["gene"]}
out = []
for mode in ["f2", "decile"]:
    d = pd.read_csv(f"out/go_{mode}.csv.gz")
    d = gte.add_flags(d, 0.05)
    d["specific"] = (d["K"] / d["n"]) <= 0.12
    sh = gte.shift_table(d)
    mem = pd.read_csv(f"out/members_{mode}.csv.gz").dropna(subset=["go_symbol"])
    tert_sets = {g: {t: set(x) for t, x in gg.groupby("tertile")["go_symbol"]} for g, gg in mem.groupby("group")}
    lead = gte.lead_gene_builder(sh, term_genes, tert_sets)
    for direction, n in [("low", 10), ("mid", 4), ("high", 10)]:
        sel = gte.pick_terms(d, sh, direction, n, 0.12, 0.5, term_genes, 5, 2.0, lead)
        sel = gte.add_median_or(d, sel)
        sel["mode"] = mode
        out.append(sel.reset_index())
res = pd.concat(out, ignore_index=True)
pd.set_option("display.width", 220)
print(res[["mode","direction","name","n_low","n_mid","n_high"] + [c for c in res.columns if c.startswith("OR") or c=="median_OR"]].to_string(index=False))
res.to_csv("selected_terms_by_mode.csv", index=False)
