#!/usr/bin/env python3
"""
si_figure_TMC.py -- SI figure, figure caption and tables for Tabula Microcebus (mouse lemur), in the same style as
the Tabula Sapiens and Tabula Muris Senis ones.

Reads (written by main_figure_TMC.py)
  analysis_TMC/TMC_group_summary.csv      fitted groups (tissue x cell type x individual)
  analysis_TMC/TMC_pair_comparisons.csv   pairs (level = donor | tissue | cell type)

Writes (in analysis_TMC/)
  S_table_TMC_groups.tex / .csv   groups (IDs G1, ...) by compartment: cell type, tissue, individual, sex, age,
                                  cells, genes
  S_table_TMC_pairs.tex / .csv    how pairs are formed
  SI_fig_TMC.pdf                  cell type x tissue grid; numbers = individuals
  SI_fig_TMC_caption.tex          LaTeX figure environment with caption (label fig:tmc-groups)

The figure is drawn at its final printed size, in the same style as every other figure of the manuscript
(Arial; 8 pt labels; supporting-information figures 6.3 in wide), so the font sizes are the sizes on the
printed page. The caption file includes it at natural size (no width= option) so LaTeX does not rescale it.

Usage:  python si_figure_TMC.py [--dir analysis_TMC] [--width 6.3] [--font 8] [--full-labels]
"""
import argparse
import re

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# Figure style: the same in every figure script of the manuscript
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,                 # editable, searchable text in the PDF
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.cal": "sans", "mathtext.sf": "sans", "mathtext.default": "regular",
    "axes.unicode_minus": False})

COMP = ["immune", "stromal", "endothelial", "epithelial", "megakaryocyte-erythroid", "germ"]
COMP_COLOR = {"immune": "#2a78d6", "stromal": "#eb6834", "endothelial": "#1baf7a", "epithelial": "#eda100",
              "megakaryocyte-erythroid": "#008300", "germ": "#e87ba4"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
SEX = {"male": "M", "female": "F"}
LEVELS = [("donor", "Between individuals"), ("tissue", "Between tissues"), ("cell type", "Between cell types")]


def sx(s):
    return SEX.get(str(s).lower(), str(s))


def tex(s):
    s = str(s)
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", " "), ("#", r"\#")]:
        s = s.replace(a, b)
    return s


def nice(t):
    return str(t).replace("_", " ")


def short_label(s):
    """Compact Cell Ontology label for the figure axis (tables keep the full label)."""
    s = re.sub(r"\b[cC][dD](\d)-positive", r"CD\1+", str(s))     # cd4-positive and CD4-positive
    s = s.replace("+, alpha-beta", "+ αβ").replace("alpha-beta", "αβ")
    s = re.sub(r"\bnk\b", "NK", s)
    return s


def longtable(colspec, header, caption, label, blocks):
    out = [rf"\begin{{longtable}}{{{colspec}}}", rf"\caption{{{caption}}}\label{{{label}}}\\",
           r"\toprule", header + r" \\", r"\midrule", r"\endfirsthead",
           r"\toprule", header + r" \\", r"\midrule", r"\endhead"]
    ncol = header.count("&") + 1
    for title, rows in blocks:
        if title and rows:
            out.append(rf"\multicolumn{{{ncol}}}{{l}}{{\textit{{{title}}}}} \\")
        out += [" & ".join(r) + r" \\" for r in rows]
    out += [r"\bottomrule", r"\end{longtable}", ""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="analysis_TMC")
    ap.add_argument("--width", type=float, default=6.3,
                    help="printed figure width in inches (default 6.3, as all SI figures)")
    ap.add_argument("--font", type=float, default=8.0, help="axis-label font size in points (as printed)")
    ap.add_argument("--full-labels", action="store_true", help="do not abbreviate cell-type labels in the figure")
    a = ap.parse_args()
    S = pd.read_csv(f"{a.dir}/TMC_group_summary.csv", dtype={"donor": str, "age": str})
    C = pd.read_csv(f"{a.dir}/TMC_pair_comparisons.csv")

    S["_c"] = S.compartment.map({c: i for i, c in enumerate(COMP)}).fillna(len(COMP))
    S = S.sort_values(["_c", "cell_type", "tissue", "donor"]).reset_index(drop=True)
    S["ID"] = [f"G{i}" for i in range(1, len(S) + 1)]
    info = S.set_index("group")
    donors = S.drop_duplicates("donor").sort_values("donor")[["donor", "sex", "age"]]
    dlab = {r.donor: f"{r.donor} ({sx(r.sex)}, {r.age})" for r in donors.itertuples()}

    # ---------------- groups table ----------------
    blocks = []
    for comp in COMP:
        sub = S[S.compartment == comp]
        if len(sub):
            blocks.append((f"{comp.capitalize()} ({len(sub)} group{'s' if len(sub) != 1 else ''})", [
                [r.ID, tex(r.cell_type), tex(nice(r.tissue)), r.donor, sx(r.sex), str(r.age),
                 f"{int(r.n_cells):,}", f"{int(r.genes_used)}"] for r in sub.itertuples()]))
    S[["ID", "compartment", "cell_type", "tissue", "donor", "sex", "age", "n_cells", "genes_used"]] \
        .rename(columns={"donor": "individual"}).to_csv(f"{a.dir}/S_table_TMC_groups.csv", index=False)
    cap_g = (r"\textbf{Tabula Microcebus groups analysed.} Each group is one cell type (Cell Ontology label, "
             r"release v1.0) from one tissue of one mouse lemur (\textit{Microcebus murinus}), profiled with 10x "
             r"Genomics 3$'$ v2 chemistry (all four individuals; confirmed from the cell barcodes), with at least 1000 "
             r"cells after the consortium's quality control. Cells flagged by the consortium as low quality or as "
             r"mixed/hybrid profiles were removed; Smart-seq2 cells were not used. Age in years. Cells: cells in the group. Genes: genes fitted "
             r"(mean count $\ge 2$, converged). IDs are used in S\ref{tab:tmc-pairs} Table.")
    with open(f"{a.dir}/S_table_TMC_groups.tex", "w") as fh:
        fh.write(longtable("l l l l c c r r", r"ID & Cell type & Tissue & Individual & Sex & Age & Cells & Genes",
                           cap_g, "tab:tmc-groups", blocks))

    # ---------------- pairs table ----------------
    prow, pblocks, counts = [], [], {}
    for lv, title in LEVELS:
        c = C[C.level == lv]
        counts[lv] = len(c)
        rows = []
        for r in c.itertuples():
            x, y = info.loc[r.group_a], info.loc[r.group_b]
            if int(x.ID[1:]) > int(y.ID[1:]):
                x, y = y, x
            if lv == "donor":
                fixed, comp = f"{nice(x.tissue)}: {x.cell_type}", f"{dlab[x.donor]} vs {dlab[y.donor]}"
            elif lv == "tissue":
                fixed, comp = f"{x.cell_type}, {x.donor}", f"{nice(x.tissue)} vs {nice(y.tissue)}"
            else:
                fixed, comp = f"{nice(x.tissue)}, {x.donor}", f"{x.cell_type} vs {y.cell_type}"
            prow.append(dict(level=lv, held_fixed=fixed, compared=comp, group_a=x.ID, group_b=y.ID))
            rows.append((int(x.ID[1:]), int(y.ID[1:]), [tex(fixed), tex(comp), f"{x.ID}--{y.ID}"]))
        rows.sort()
        if lv == "cell type" and len(c):        # summarise, as for Tabula Sapiens
            key = pd.DataFrame([dict(tissue=info.loc[r.group_a].tissue, donor=info.loc[r.group_a].donor)
                                for r in c.itertuples()])
            summ = []
            for (tis, don), v in key.groupby(["tissue", "donor"]):
                k = S[(S.tissue == tis) & (S.donor == don)].cell_type.nunique()
                summ.append((-len(v), [tex(f"{nice(tis)}, {don}"), f"{k} cell types",
                                      f"{len(v)} pair" + ("s" if len(v) != 1 else "")]))
            pblocks.append((f"{title} ({len(c)} pairs)", [s for _, s in sorted(summ, key=lambda t: t[0])]))
        else:
            pblocks.append((f"{title} ({len(c)} pairs)", [t[2] for t in rows]))
    pd.DataFrame(prow).to_csv(f"{a.dir}/S_table_TMC_pairs.csv", index=False)
    cap_p = (rf"\textbf{{How pairs of groups are formed (Tabula Microcebus).}} Two groups are compared only when they "
             rf"differ in exactly one factor. Individual pairs: same tissue and cell type, different individual "
             rf"({counts['donor']} pairs). Tissue pairs: same cell type and individual, different tissue "
             rf"({counts['tissue']} pairs" + ("" if counts["tissue"] else
                                              "; no cell type reaches 1000 cells in two tissues of one individual")
             + r"). Cell-type pairs: same tissue and individual, different cell type "
             rf"({counts['cell type']} pairs, summarised by tissue and individual; a tissue with $k$ cell types from one "
             r"individual gives $k(k-1)/2$ pairs). Group IDs refer to S\ref{tab:tmc-groups} Table.")
    with open(f"{a.dir}/S_table_TMC_pairs.tex", "w") as fh:
        fh.write(longtable(r"p{0.40\linewidth} p{0.42\linewidth} l", r"Held fixed & Compared & Groups",
                           cap_p, "tab:tmc-pairs", pblocks))

    # ---------------- SI figure (drawn at printed size, as for Tabula Sapiens) ----------------
    FS = a.font                       # axis labels, legend
    FS_CELL = FS - 0.5                # individual numbers in boxes (7.5 pt; shrunk only if a box is too narrow)
    FS_CELL_MIN = 5.0
    plt.rcParams.update({"font.size": FS})
    rows = S.drop_duplicates(["compartment", "cell_type"])[["compartment", "cell_type"]].reset_index(drop=True)
    ylabels = [r.cell_type if a.full_labels else short_label(r.cell_type) for r in rows.itertuples()]
    # columns: tissues by number of groups; ties in order of first appearance (the same with every pandas version)
    cnt = S.tissue.value_counts()
    tissues = sorted(cnt.index, key=lambda t: (-cnt[t], list(S.tissue).index(t)))
    num = {d: str(i) for i, d in enumerate(sorted(S.donor.unique(), key=lambda d: int(d[1:]) if d[1:].isdigit() else d), 1)}
    row_h = max(0.15, FS * 1.4 / 72)   # inches per row
    comps = [c for c in COMP if c in set(S.compartment)]
    ncol_leg = len(comps) if len(comps) <= 4 else 3

    fig = plt.figure(figsize=(a.width, 4))

    def text_size(s, fs, weight="normal"):
        t = fig.text(0, 0, s, fontsize=fs, fontweight=weight)
        bb = t.get_window_extent(fig.canvas.get_renderer())
        t.remove()
        return bb.width / fig.dpi, bb.height / fig.dpi

    lab_w = max(text_size(l, FS)[0] for l in ylabels) + 0.06
    bot_h = 0.32 if ncol_leg == len(comps) else 0.5                     # legend (one or two lines)
    grid_w = a.width - lab_w - 0.02
    cw = grid_w / len(tissues)                                          # inches per tissue column
    H = len(rows) * row_h + bot_h
    fig.set_size_inches(a.width, H)
    ax = fig.add_axes([lab_w / a.width, bot_h / H, grid_w / a.width, len(rows) * row_h / H])

    for i, r in enumerate(rows.itertuples()):
        ax.axhline(i, color=GRID, lw=0.4, zorder=0)
        for j, tis in enumerate(tissues):
            v = S[(S.cell_type == r.cell_type) & (S.tissue == tis)]
            if not len(v):
                continue
            col = COMP_COLOR.get(r.compartment, MUTED)
            rep = len(v) > 1
            ax.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, fc=col, alpha=0.45 if rep else 0.18,
                                   ec=col if rep else "none", lw=1.0, zorder=2))
            s = ",".join(num[d] for d in sorted(v.donor, key=lambda d: num[d]))
            weight = "bold" if rep else "normal"
            fs = FS_CELL
            while fs > FS_CELL_MIN and text_size(s, fs, weight)[0] > 0.9 * cw:
                fs -= 0.25
            ax.text(j, i, s, ha="center", va="center", fontsize=fs, fontweight=weight, color=INK, zorder=3)
    for j in range(len(tissues)):
        ax.axvline(j, color=GRID, lw=0.4, zorder=0)
    ax.set_xlim(-0.5, len(tissues) - 0.5); ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xticks(range(len(tissues)), [nice(t) for t in tissues], rotation=90, ha="center", va="bottom")
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)), ylabels)
    for lab, r in zip(ax.get_yticklabels(), rows.itertuples()):
        lab.set_color(COMP_COLOR.get(r.compartment, INK))
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0, pad=2)
    for comp in comps:
        ax.add_patch(Rectangle((0, 0), 0, 0, fc=COMP_COLOR[comp], alpha=0.45, ec=COMP_COLOR[comp], label=comp))
    ax.legend(loc="upper center", frameon=False, fontsize=FS, bbox_to_anchor=(0.5, -0.003), ncol=ncol_leg,
              handlelength=1.2, columnspacing=1.5, borderaxespad=0.2)
    fig.savefig(f"{a.dir}/SI_fig_TMC.pdf", bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)

    n_rep = sum(len(v) > 1 for _, v in S.groupby(["tissue", "cell_type"]))
    cap_f = (rf"\textbf{{Tabula Microcebus groups and how they are compared.}} Rows: cell types (Cell Ontology "
             rf"label, coloured by compartment); columns: tissues. A box marks a group, i.e.\ at least 1000 cells of "
             rf"that cell type in that tissue from one individual; the numbers in the box are the individuals "
             rf"({', '.join(f'{num[r.donor]} = {r.donor}, {sx(r.sex)} {r.age} y' for r in donors.itertuples())}). "
             rf"Bold, outlined boxes: the same cell type and tissue in two individuals ({n_rep} replicate sets, giving "
             rf"the {counts['donor']} individual pairs). " + (
                 rf"Groups in the same row with a shared individual number give tissue pairs ({counts['tissue']}); "
                 if counts["tissue"] else
                 r"No cell type reaches 1000 cells in two tissues of the same individual, so there are no tissue "
                 r"pairs. ") +
             rf"Groups in the same column with a shared number give cell-type pairs ({counts['cell type']}). All groups: {len(S)} (S\ref{{tab:tmc-groups}} Table); pairs: "
             r"S\ref{tab:tmc-pairs} Table." + ("" if a.full_labels else
             r" Cell-type labels are shortened in the figure (CD4+/CD8+ = CD4-/CD8-positive, $\alpha\beta$ = "
             r"alpha-beta); full labels are in S\ref{tab:tmc-groups} Table."))
    with open(f"{a.dir}/SI_fig_TMC_caption.tex", "w") as fh:
        fh.write("\n".join([r"\begin{figure}[!ht]", r"\centering",
                            r"\includegraphics{SI_fig_TMC.pdf}",   # natural size: fonts print at their set size
                            rf"\caption{{{cap_f}}}", r"\label{fig:tmc-groups}", r"\end{figure}", ""]))

    print(f"groups: {len(S)} (G1-G{len(S)}), individuals {', '.join(dlab.values())}")
    print("pairs: " + ", ".join(f"{lv} {n}" for lv, n in counts.items()))
    print(f"wrote {a.dir}/S_table_TMC_groups.tex/.csv, S_table_TMC_pairs.tex/.csv, SI_fig_TMC.pdf, "
          f"SI_fig_TMC_caption.tex")


if __name__ == "__main__":
    main()
