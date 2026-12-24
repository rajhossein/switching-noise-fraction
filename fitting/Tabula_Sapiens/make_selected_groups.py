#!/usr/bin/env python3
"""
make_selected_groups.py -- build the list of Tabula Sapiens groups to fit, from the
per-donor inventory written by

    python tabula_extract.py --h5ad Tabula_Sapiens_metadata.csv --dry-run --split-donor --outdir inventory_donor

Writes
    selected_groups.csv   groups to extract and fit (tissue, cell_type, donor, n_cells,
                          family, compartment, age, sex)
    excluded_groups.csv   groups with >= MIN_CELLS cells that were left out, with the reason
    TS_donors.csv         the donors used: age, sex, number of groups and tissues

Usage
    python make_selected_groups.py                       # default paths
    python make_selected_groups.py --manifest inventory_donor/manifest.csv --min-cells 1000
"""
import argparse

import pandas as pd

# ---------------------------------------------------------------------------
# Donor age and sex: Tabula Sapiens donor summary
# https://tabula-sapiens.sf.czbiohub.org/donorsummary  (release 1.0 donors TSP1-TSP15)
# ---------------------------------------------------------------------------
DONORS = pd.DataFrame(
    [("TSP1", 59, "F"), ("TSP2", 61, "F"), ("TSP3", 57, "F"), ("TSP4", 38, "F"),
     ("TSP5", 40, "F"), ("TSP6", 67, "M"), ("TSP7", 69, "F"), ("TSP8", 56, "M"),
     ("TSP9", 37, "M"), ("TSP10", 33, "M"), ("TSP11", 42, "M"), ("TSP12", 74, "M"),
     ("TSP13", 22, "M"), ("TSP14", 59, "M"), ("TSP15", 46, "M")],
    columns=["donor", "age", "sex"])

# ---------------------------------------------------------------------------
# Exclusion rules (cell_ontology_class -> reason)
# ---------------------------------------------------------------------------
EXCLUDE_TYPE = {
    "erythrocyte":     "anucleate; no transcription",
    "neutrophil":      "very low RNA content; poor droplet data",
    "cd24 neutrophil": "very low RNA content; poor droplet data",
    "epithelial cell": "broad label; tissue has specific epithelial labels",
    "immune cell":     "broad label",
    "myeloid cell":    "broad label",
    "t cell":          "broad label; specific T-cell labels exist",
    "monocyte":        "unresolved monocyte label; classical monocyte used instead",
    "stromal cell":    "broad label",
}
EXCLUDE_PAIR = {("Heart", "hepatocyte"): "hepatocytes in heart: implausible label"}

# ---------------------------------------------------------------------------
# Cell-type families (for cross-tissue comparisons) and compartments
# ---------------------------------------------------------------------------
FAMILY = {
    "macrophage": "macrophage", "classical monocyte": "monocyte",
    "fibroblast": "fibroblast", "fibroblast of breast": "fibroblast",
    "endothelial cell": "endothelial", "endothelial cell of vascular tree": "endothelial",
    "cardiac endothelial cell": "endothelial", "vein endothelial cell": "endothelial",
    "basal cell": "basal", "basal cell of prostate epithelium": "basal",
    "b cell": "B cell", "memory b cell": "B cell", "naive b cell": "B cell",
    "plasma cell": "plasma cell", "nk cell": "NK cell", "type i nk t cell": "NK T cell",
    "innate lymphoid cell": "ILC",
    "smooth muscle cell": "smooth muscle", "vascular associated smooth muscle cell": "smooth muscle",
    "mesenchymal stem cell": "mesenchymal stem cell",
}
FAMILY_COMPARTMENT = {
    "macrophage": "immune", "monocyte": "immune", "B cell": "immune", "plasma cell": "immune",
    "NK cell": "immune", "NK T cell": "immune", "ILC": "immune",
    "CD4 T cell": "immune", "CD8 T cell": "immune",
    "fibroblast": "stromal", "smooth muscle": "stromal", "mesenchymal stem cell": "stromal",
    "endothelial": "endothelial", "basal": "epithelial",
}
TISSUE_SPECIFIC_COMPARTMENT = {        # everything else tissue-specific is epithelial
    "dn3 thymocyte": "immune",
    "skeletal muscle satellite stem cell": "stromal",
    "cardiac muscle cell": "stromal",
}


def family(ct):
    if ct in FAMILY:
        return FAMILY[ct]
    if "cd4" in ct:
        return "CD4 T cell"
    if "cd8" in ct:
        return "CD8 T cell"
    return "tissue-specific"


def compartment(fam, ct):
    if fam in FAMILY_COMPARTMENT:
        return FAMILY_COMPARTMENT[fam]
    return TISSUE_SPECIFIC_COMPARTMENT.get(ct, "epithelial")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="inventory_donor/manifest.csv")
    ap.add_argument("--min-cells", type=int, default=1000)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    m = pd.read_csv(a.manifest)
    ok = m[m.n_cells >= a.min_cells].copy()
    ok = ok[ok.donor != "pooled"]                      # per-donor groups only

    ok["exclude_reason"] = ok.cell_type.map(EXCLUDE_TYPE).fillna("")
    for (t, ct), why in EXCLUDE_PAIR.items():
        ok.loc[(ok.tissue == t) & (ok.cell_type == ct), "exclude_reason"] = why

    ok["family"] = ok.cell_type.map(family)
    ok["compartment"] = [compartment(f, c) for f, c in zip(ok.family, ok.cell_type)]
    ok = ok.merge(DONORS, on="donor", how="left")
    if ok.age.isna().any():
        print("WARNING: donors without age/sex:", sorted(ok.loc[ok.age.isna(), "donor"].unique()))

    sel = ok[ok.exclude_reason == ""].sort_values(
        ["compartment", "family", "cell_type", "tissue", "donor"])
    exc = ok[ok.exclude_reason != ""].sort_values(["exclude_reason", "tissue", "cell_type"])

    cols = ["tissue", "cell_type", "donor", "n_cells", "family", "compartment", "age", "sex"]
    sel[cols].to_csv(f"{a.outdir}/selected_groups.csv", index=False)
    exc[["tissue", "cell_type", "donor", "n_cells", "exclude_reason"]].to_csv(
        f"{a.outdir}/excluded_groups.csv", index=False)

    don = (sel.groupby("donor").agg(groups=("tissue", "size"), tissues=("tissue", "nunique"))
              .reset_index().merge(DONORS, on="donor")
              .sort_values("groups", ascending=False)[["donor", "age", "sex", "groups", "tissues"]])
    don.to_csv(f"{a.outdir}/TS_donors.csv", index=False)

    print(f"groups with >= {a.min_cells} cells: {len(ok)}")
    print(f"selected: {len(sel)} groups, {sel.cell_type.nunique()} cell types, "
          f"{sel.tissue.nunique()} tissues, {sel.donor.nunique()} donors; excluded: {len(exc)}")
    print("by compartment:", sel.compartment.value_counts().to_dict())
    print("by sex:", sel.sex.value_counts().to_dict())
    print("\n" + don.to_string(index=False))


if __name__ == "__main__":
    main()
