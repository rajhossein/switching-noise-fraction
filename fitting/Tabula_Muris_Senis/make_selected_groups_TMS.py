#!/usr/bin/env python3
"""
make_selected_groups_TMS.py -- choose the Tabula Muris Senis (droplet) groups to fit, from the two
inventories written by run_TMS_pipeline.sh step 3:

    inventory_TMS_age/manifest.csv     tissue x cell type x age   (mice of one age pooled)
    inventory_TMS_mouse/manifest.csv   tissue x cell type x mouse

Two uses of TMS (HANDOVER.md):
  ageing  : (tissue, cell type) with >= MIN_CELLS cells at >= MIN_AGES ages -> all those age groups
  young   : every 3m (young-adult) group with >= MIN_CELLS cells -> cross-species comparison with TS
Replicates: per-mouse groups with >= MIN_CELLS cells for any selected (tissue, cell type) -> checks
  mouse-to-mouse variation within an age (as the donor pairs did in TS).

Writes
  coverage_TMS.csv                 every (tissue, cell type): cells per age, #ages passing, excluded?
  selected_groups_TMS_age.csv      tissue, cell_type, donor(=age), n_cells, age_m, sex, n_mice, mice,
                                   arms (ageing/young), family, compartment
  selected_groups_TMS_mouse.csv    tissue, cell_type, donor(=mouse.id), n_cells, age_m, sex, family, compartment
  excluded_groups_TMS.csv          groups with >= MIN_CELLS left out, with the reason
Note: in TMS droplet the 21m mice are female and the 24m/30m mice male -> sex is confounded with age.
"""
import argparse
import re

import pandas as pd

EXCLUDE_TYPE = {   # same principles as TS (low-RNA granulocytes, anucleate cells, broad labels)
    "granulocyte":        "neutrophil-like; very low RNA content (as TS neutrophils)",
    "erythrocyte":        "anucleate; no transcription",
    "myeloid cell":       "broad label",
    "lymphocyte":         "broad label",
    "leukocyte":          "broad label",
    "immune cell":        "broad label",
    "epithelial cell":    "broad label",
    "stromal cell":       "broad label",
    "mesenchymal cell":   "broad label",
    "bladder cell":       "broad label (bladder stromal/mesenchymal)",
    "epidermal cell":     "broad label",
    "professional antigen presenting cell": "broad label",
}
EXCLUDE_PAIR = {}

FAMILY = {   # mouse label -> family shared with Tabula Sapiens (for the cross-species figure)
    "B cell": "B cell", "naive B cell": "B cell", "immature B cell": "B cell", "precursor B cell": "B cell",
    "plasma cell": "plasma cell",
    "T cell": "T cell", "mature NK T cell": "NK T cell", "NK cell": "NK cell",
    "macrophage": "macrophage", "lung macrophage": "macrophage", "Kupffer cell": "macrophage",
    "alveolar macrophage": "macrophage",
    "classical monocyte": "monocyte", "intermediate monocyte": "monocyte", "monocyte": "monocyte",
    "non-classical monocyte": "monocyte",
    "fibroblast": "fibroblast", "fibroblast of lung": "fibroblast", "fibroblast of cardiac tissue": "fibroblast",
    "endothelial cell": "endothelial", "endothelial cell of coronary artery": "endothelial",
    "lung endothelial cell": "endothelial", "vein endothelial cell": "endothelial",
    "basal cell of epidermis": "basal", "basal cell": "basal",
    "keratinocyte": "keratinocyte",
    "mesenchymal stem cell": "mesenchymal stem cell",
    "mesenchymal progenitor cell": "mesenchymal stem cell",
    "smooth muscle cell": "smooth muscle",
}
FAMILY_COMPARTMENT = {
    "B cell": "immune", "plasma cell": "immune", "T cell": "immune", "NK T cell": "immune",
    "NK cell": "immune", "macrophage": "immune", "monocyte": "immune",
    "fibroblast": "stromal", "mesenchymal stem cell": "stromal", "smooth muscle": "stromal",
    "endothelial": "endothelial", "basal": "epithelial", "keratinocyte": "epithelial",
}
IMMUNE_WORDS = re.compile(r"monocyte|granulocyt|erythroblast|promonocyte|hematopoietic|thymocyte|"
                          r"dendritic|mast|neutrophil|basophil|leukocyte|lymph", re.I)
STROMAL_WORDS = re.compile(r"chondrocyte|muscle|satellite|pericyte|mesench|adipo|fibro", re.I)


def family(ct):
    return FAMILY.get(ct, "tissue-specific")


def compartment(fam, ct):
    if fam in FAMILY_COMPARTMENT:
        return FAMILY_COMPARTMENT[fam]
    if IMMUNE_WORDS.search(ct):
        return "immune"
    if STROMAL_WORDS.search(ct):
        return "stromal"
    if "endothelial" in ct:
        return "endothelial"
    return "epithelial"


def age_months(s):
    return int(re.match(r"(\d+)", str(s)).group(1))


def annotate(df):
    df["exclude_reason"] = df.cell_type.map(EXCLUDE_TYPE).fillna("")
    for (t, ct), why in EXCLUDE_PAIR.items():
        df.loc[(df.tissue == t) & (df.cell_type == ct), "exclude_reason"] = why
    df["family"] = df.cell_type.map(family)
    df["compartment"] = [compartment(f, c) for f, c in zip(df.family, df.cell_type)]
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--age-manifest", default="inventory_TMS_age/manifest.csv")
    ap.add_argument("--mouse-manifest", default="inventory_TMS_mouse/manifest.csv")
    ap.add_argument("--min-cells", type=int, default=1000)
    ap.add_argument("--min-ages", type=int, default=3, help="ages needed for the ageing series")
    ap.add_argument("--young-age", default="3m")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    ag = pd.read_csv(a.age_manifest, dtype={"donor": str})
    ag = ag[ag.donor != "pooled"].copy()
    ag["age_m"] = ag.donor.map(age_months)
    ag["mice"] = ag["mouse.id"].astype(str)
    ag["n_mice"] = ag.mice.str.split(";").str.len()
    ag = annotate(ag)
    ag["passes"] = ag.n_cells >= a.min_cells

    # coverage table: every (tissue, cell type) x age
    cov = ag.pivot_table(index=["tissue", "cell_type"], columns="age_m", values="n_cells",
                         aggfunc="sum", fill_value=0)
    cov.columns = [f"{c}m" for c in cov.columns]
    cov["ages_passing"] = (cov >= a.min_cells).sum(axis=1)
    cov = cov.reset_index().merge(ag[["tissue", "cell_type", "exclude_reason"]].drop_duplicates(),
                                  on=["tissue", "cell_type"])
    cov = cov.sort_values(["ages_passing", "tissue"], ascending=[False, True])
    cov.to_csv(f"{a.outdir}/coverage_TMS.csv", index=False)

    ok = ag[ag.passes]
    npass = ok.groupby(["tissue", "cell_type"]).size()
    ageing_pairs = set(npass[npass >= a.min_ages].index)
    ok = ok.assign(
        ageing=[(t, c) in ageing_pairs for t, c in zip(ok.tissue, ok.cell_type)],
        young=ok.donor == a.young_age)
    ok["arms"] = ok.apply(lambda r: "+".join(x for x in ["ageing", "young"] if r[x]), axis=1)
    cand = ok[ok.arms != ""]
    sel = cand[cand.exclude_reason == ""].sort_values(["compartment", "family", "cell_type", "tissue", "age_m"])
    cols = ["tissue", "cell_type", "donor", "n_cells", "age_m", "sex", "n_mice", "mice",
            "arms", "family", "compartment"]
    sel[cols].to_csv(f"{a.outdir}/selected_groups_TMS_age.csv", index=False)

    # per-mouse replicates for the selected (tissue, cell type)
    mo = pd.read_csv(a.mouse_manifest, dtype={"donor": str})
    mo = annotate(mo[(mo.donor != "pooled") & (mo.n_cells >= a.min_cells)].copy())
    mo["age_m"] = mo.age.map(age_months)
    keep = set(zip(sel.tissue, sel.cell_type))
    inkeep = pd.Series([(t, c) in keep for t, c in zip(mo.tissue, mo.cell_type)], index=mo.index)
    # a channel loaded with cells from two mice (combined ID such as 3-M-7/8) is not a single mouse
    two = (mo.exclude_reason == "") & mo.donor.str.contains("/", regex=False)
    mo.loc[two, "exclude_reason"] = "cells of two mice in one channel (combined mouse ID)"
    msel = mo[inkeep & (mo.exclude_reason == "")]
    msel = msel.sort_values(["tissue", "cell_type", "age_m", "donor"])
    msel[["tissue", "cell_type", "donor", "n_cells", "age_m", "sex", "family", "compartment"]].to_csv(
        f"{a.outdir}/selected_groups_TMS_mouse.csv", index=False)

    exc = pd.concat([ok[ok.exclude_reason != ""].assign(grouping="age"),
                     mo[mo.exclude_reason != ""].assign(grouping="mouse")])
    exc[["grouping", "tissue", "cell_type", "donor", "n_cells", "exclude_reason"]].to_csv(
        f"{a.outdir}/excluded_groups_TMS.csv", index=False)

    # ---- report ----
    print(f"age-pooled groups with >= {a.min_cells} cells: {len(ok)}")
    print(f"selected (age-pooled): {len(sel)} groups = ageing {int(sel.ageing.sum())}, "
          f"young {int(sel.young.sum())} (overlap {int((sel.ageing & sel.young).sum())}); "
          f"{sel.cell_type.nunique()} cell types, {sel.tissue.nunique()} tissues")
    print(f"selected (per-mouse replicates): {len(msel)} groups from {msel.donor.nunique()} mice")
    print(f"excluded: {len(exc)}")
    print("\nageing series (cells per age; '.' = below threshold):")
    s = sel[sel.ageing].pivot_table(index=["tissue", "cell_type"], columns="age_m",
                                    values="n_cells", aggfunc="sum")
    s.columns = [f"{c}m" for c in s.columns]
    print(s.fillna(0).astype(int).replace(0, ".").to_string())
    print("\nyoung (3m) groups:")
    print(sel[sel.young][["tissue", "cell_type", "n_cells", "sex", "n_mice", "family"]].to_string(index=False))
    print("\nsex by age (selected age-pooled groups):")
    print(sel.groupby("age_m").sex.agg(lambda x: sorted(set(";".join(x).split(";")))).to_string())


if __name__ == "__main__":
    main()
