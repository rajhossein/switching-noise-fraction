#!/usr/bin/env python3
"""
make_selected_groups_TMC.py -- choose the Tabula Microcebus (mouse lemur, 10x 3' v2) groups to fit,
from the per-individual inventory (run_TMC_pipeline.sh step 3):

    inventory_TMC_nocontamfilter/manifest.csv   (default: consortium cells, low-quality + mix/hybrid removed)
    inventory_TMC/manifest.csv                  (also drops possibly-contaminated barcodes)

Same rules as Tabula Sapiens: one group per tissue x cell_ontology_class_v1 x individual, >= MIN_CELLS cells;
neutrophils (low RNA), anucleate cells and broad labels excluded.

Writes selected_groups_TMC.csv, excluded_groups_TMC.csv, TMC_individuals.csv
"""
import argparse

import pandas as pd

EXCLUDE_TYPE = {
    "neutrophil":      "very low RNA content; poor droplet data (as TS)",
    "erythrocyte":     "anucleate; no transcription",
    "epidermal cell":  "broad label; skin has specific epidermal labels",
    "T cell":          "broad label; specific CD4/CD8 T-cell labels exist (as TS)",
    "immune cell": "broad label", "leukocyte": "broad label", "lymphocyte": "broad label",
    "myeloid cell": "broad label", "stromal cell": "broad label", "epithelial cell": "broad label",
}
EXCLUDE_PAIR = {}

FAMILY = {   # lemur label -> family shared with Tabula Sapiens / Tabula Muris Senis
    "B cell": "B cell", "plasma cell": "plasma cell",
    "CD4-positive, alpha-beta T cell": "CD4 T cell", "CD8-positive, alpha-beta T cell": "CD8 T cell",
    "natural killer cell": "NK cell", "natural killer T cell": "NK T cell",
    "macrophage": "macrophage", "alveolar macrophage": "macrophage",
    "monocyte": "monocyte", "classical monocyte": "monocyte", "non-classical monocyte": "monocyte",
    "fibroblast": "fibroblast",
    "endothelial cell": "endothelial", "capillary endothelial cell": "endothelial",
    "basal cell of epidermis": "basal", "basal cell": "basal",
    "oral mucosa squamous cell": "keratinocyte", "keratinocyte": "keratinocyte",
    "mesenchymal stem cell": "mesenchymal stem cell", "smooth muscle cell": "smooth muscle",
}
FAMILY_COMPARTMENT = {
    "B cell": "immune", "plasma cell": "immune", "CD4 T cell": "immune", "CD8 T cell": "immune",
    "NK cell": "immune", "NK T cell": "immune", "macrophage": "immune", "monocyte": "immune",
    "fibroblast": "stromal", "mesenchymal stem cell": "stromal", "smooth muscle": "stromal",
    "endothelial": "endothelial", "basal": "epithelial", "keratinocyte": "epithelial",
}
TISSUE_SPECIFIC_COMPARTMENT = {
    "erythroid lineage cell": "megakaryocyte-erythroid",
    "spermatid": "germ", "spermatocyte": "germ",
}


def family(ct):
    return FAMILY.get(ct, "tissue-specific")


def compartment(fam, ct):
    return FAMILY_COMPARTMENT.get(fam) or TISSUE_SPECIFIC_COMPARTMENT.get(ct, "epithelial")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="inventory_TMC_nocontamfilter/manifest.csv")
    ap.add_argument("--min-cells", type=int, default=1000)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    m = pd.read_csv(a.manifest, dtype={"donor": str, "age": str})
    ok = m[(m.n_cells >= a.min_cells) & (m.donor != "pooled")].copy()
    ok["exclude_reason"] = ok.cell_type.map(EXCLUDE_TYPE).fillna("")
    for (t, ct), why in EXCLUDE_PAIR.items():
        ok.loc[(ok.tissue == t) & (ok.cell_type == ct), "exclude_reason"] = why
    ok["family"] = ok.cell_type.map(family)
    ok["compartment"] = [compartment(f, c) for f, c in zip(ok.family, ok.cell_type)]

    sel = ok[ok.exclude_reason == ""].sort_values(["compartment", "family", "cell_type", "tissue", "donor"])
    exc = ok[ok.exclude_reason != ""].sort_values(["exclude_reason", "tissue", "cell_type"])
    cols = ["tissue", "cell_type", "donor", "n_cells", "family", "compartment", "age", "sex"]
    sel[cols].to_csv(f"{a.outdir}/selected_groups_TMC.csv", index=False)
    exc[["tissue", "cell_type", "donor", "n_cells", "exclude_reason"]].to_csv(
        f"{a.outdir}/excluded_groups_TMC.csv", index=False)

    ind = (sel.groupby(["donor", "age", "sex"]).agg(groups=("tissue", "size"), tissues=("tissue", "nunique"))
              .reset_index().sort_values("groups", ascending=False))
    ind.to_csv(f"{a.outdir}/TMC_individuals.csv", index=False)

    rep = sel.groupby(["tissue", "cell_type"]).donor.agg(lambda x: ",".join(sorted(x)))
    rep = rep[rep.str.contains(",")]

    print(f"manifest: {a.manifest}")
    print(f"groups with >= {a.min_cells} cells: {len(ok)}; selected {len(sel)} "
          f"({sel.cell_type.nunique()} cell types, {sel.tissue.nunique()} tissues, "
          f"{sel.donor.nunique()} individuals); excluded {len(exc)}")
    print("excluded by reason:", exc.exclude_reason.value_counts().to_dict())
    print("by compartment:", sel.compartment.value_counts().to_dict())
    print("\n" + sel[cols].to_string(index=False))
    print("\nsame tissue x cell type in >= 2 individuals (donor replicate pairs):")
    print(rep.to_string() if len(rep) else "  none")
    print("\n" + ind.to_string(index=False))


if __name__ == "__main__":
    main()
