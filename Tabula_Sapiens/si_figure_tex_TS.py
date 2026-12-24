#!/usr/bin/env python3
"""
si_figure_tex_TS.py -- SI figure, figure caption and tables for Tabula Sapiens.

Reads (written by main_figure_TS.py)
  analysis_TS/TS_group_summary.csv      fitted groups (tissue x cell type x donor)
  analysis_TS/TS_pair_comparisons.csv   pairs (level = donor | tissue | cell type)

Writes (in analysis_TS/)
  S_table_TS_groups.tex / .csv   groups (IDs G1, ...) by compartment: cell type, tissue, donor, sex, age, cells, genes
  S_table_TS_pairs.tex / .csv    how pairs are formed
  SI_fig_TS.pdf                  cell type x tissue grid; numbers = donors (TSPn)
  SI_fig_TS_caption.tex          LaTeX figure environment with caption (label fig:ts-groups)

Group IDs: compartment -> cell-type family -> cell type -> tissue -> donor, as in the published S1 Table.

The figure is drawn at its final printed size, in the same style as every other figure of the manuscript
(Arial; 8 pt labels; supporting-information figures 6.3 in wide), so the font sizes are the sizes on the
printed page. The caption file includes it at natural size (no width= option) so LaTeX does not rescale it.

Usage:  python si_figure_tex_TS.py [--dir analysis_TS] [--width 6.3] [--font 8] [--full-labels]
"""
import argparse
import math
import re

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Figure style: the same in every figure script of the manuscript
plt.rcParams.update({
    "pdf.fonttype": 42, "ps.fonttype": 42,                 # editable, searchable text in the PDF
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.cal": "sans", "mathtext.sf": "sans", "mathtext.default": "regular",
    "axes.unicode_minus": False})
from matplotlib.patches import Rectangle

COMP = ["immune", "stromal", "endothelial", "epithelial"]
COMP_COLOR = {"immune": "#2a78d6", "stromal": "#eb6834", "endothelial": "#1baf7a", "epithelial": "#eda100"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
# family order within each compartment; tissue-specific cell types come last
FAMILY_ORDER = ["B cell", "CD4 T cell", "CD8 T cell", "ILC", "NK T cell", "NK cell", "macrophage", "monocyte",
                "plasma cell", "fibroblast", "mesenchymal stem cell", "smooth muscle", "endothelial", "basal"]
LEVELS = [("donor", "Between donors"), ("tissue", "Between tissues"), ("cell type", "Between cell types")]


def tex(s):
    s = str(s)
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", " "), ("#", r"\#")]:
        s = s.replace(a, b)
    return s


def nice(t):
    return str(t).replace("_", " ")


def short_label(s):
    """Compact Cell Ontology label for the figure axis (tables keep the full label)."""
    s = re.sub(r"\bcd(\d)-positive", r"CD\1+", str(s))
    # keep the comma: "cd4-positive, alpha-beta t cell" and "cd4-positive alpha-beta t cell" are different
    # labels of the release and must not collapse onto the same axis label (item 13)
    s = s.replace("+, alpha-beta", "+, αβ").replace("alpha-beta", "αβ")
    s = re.sub(r"\bnk\b", "NK", s)
    # Cell Ontology capitalisation, as in S1 Table (item 13)
    s = re.sub(r"\bb cell", "B cell", s)
    s = re.sub(r"\bt cell", "T cell", s)
    s = re.sub(r"\bdn3\b", "DN3", s)
    s = re.sub(r"\btype ii\b", "type II", s)
    s = re.sub(r"\btype i\b", "type I", s)
    return s


def dnum(d):
    m = re.search(r"(\d+)$", str(d))
    return int(m.group(1)) if m else 0


def plural(n, word):
    return f"{n} {word}" + ("" if n == 1 else "s")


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


def order_groups(S):
    S = S.copy()
    S["_c"] = S.compartment.map({c: i for i, c in enumerate(COMP)}).fillna(len(COMP))
    S["_f"] = S.family.map({f: i for i, f in enumerate(FAMILY_ORDER)}).fillna(len(FAMILY_ORDER))
    return S.sort_values(["_c", "_f", "cell_type", "tissue", "donor"]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="analysis_TS")
    ap.add_argument("--width", type=float, default=6.3,
                    help="printed figure width in inches (default 6.3, as all SI figures)")
    ap.add_argument("--font", type=float, default=8.0, help="axis-label font size in points (as printed)")
    ap.add_argument("--full-labels", action="store_true", help="do not abbreviate cell-type labels in the figure")
    a = ap.parse_args()
    S = order_groups(pd.read_csv(f"{a.dir}/TS_group_summary.csv", dtype={"donor": str}))
    C = pd.read_csv(f"{a.dir}/TS_pair_comparisons.csv")
    S["ID"] = [f"G{i}" for i in range(1, len(S) + 1)]
    info = S.set_index("group")
    donors = S.drop_duplicates("donor")[["donor", "sex", "age"]].copy()
    donors["n"] = donors.donor.map(dnum)
    donors = donors.sort_values("n")
    dlab = {r.donor: f"{r.donor} ({r.sex}, {int(r.age)})" for r in donors.itertuples()}

    # ---------------- groups table ----------------
    blocks = []
    for comp in COMP:
        sub = S[S.compartment == comp]
        if len(sub):
            blocks.append((f"{comp.capitalize()} ({plural(len(sub), 'group')})", [
                [r.ID, tex(r.cell_type), tex(nice(r.tissue)), r.donor, r.sex, f"{int(r.age)}",
                 f"{int(r.n_cells):,}", f"{int(r.genes_used)}"] for r in sub.itertuples()]))
    S[["ID", "compartment", "cell_type", "tissue", "donor", "sex", "age", "n_cells", "genes_used"]] \
        .to_csv(f"{a.dir}/S_table_TS_groups.csv", index=False)
    cap_g = (r"\textbf{Tabula Sapiens groups analysed.} Each group is one cell type (Cell Ontology label) from one "
             r"tissue of one donor, profiled with 10x Genomics 3$'$ v3 chemistry, with at least 1000 cells after the "
             r"consortium's quality control ($\ge 2500$ UMIs and $\ge 200$ genes per cell). Age in years. Cells: cells "
             r"in the group. Genes: genes fitted (mean count $\ge 2$, converged). IDs are used in "
             r"S\ref{tab:ts-pairs} Table.")
    with open(f"{a.dir}/S_table_TS_groups.tex", "w") as fh:
        fh.write(longtable("l l l l c c r r", r"ID & Cell type & Tissue & Donor & Sex & Age & Cells & Genes",
                           cap_g, "tab:ts-groups", blocks))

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
        if lv == "cell type" and len(c):
            key = pd.DataFrame([dict(tissue=info.loc[r.group_a].tissue, donor=info.loc[r.group_a].donor)
                                for r in c.itertuples()])
            summ = []
            for (tis, don), v in key.groupby(["tissue", "donor"]):
                k = S[(S.tissue == tis) & (S.donor == don)].cell_type.nunique()
                summ.append((-len(v), [tex(f"{nice(tis)}, {don}"), f"{k} cell types", plural(len(v), "pair")]))
            pblocks.append((f"{title} ({plural(len(c), 'pair')})", [s for _, s in sorted(summ, key=lambda t: t[0])]))
        else:
            pblocks.append((f"{title} ({plural(len(c), 'pair')})", [t[2] for t in rows]))
    pd.DataFrame(prow).to_csv(f"{a.dir}/S_table_TS_pairs.csv", index=False)
    rep = [v for _, v in S.groupby(["tissue", "cell_type"]) if len(v) > 1]
    cap_p = (rf"\textbf{{How pairs of groups are formed.}} Two groups are compared only when they differ in exactly "
             rf"one factor. Donor pairs: same tissue and cell type, different donor ({counts['donor']} pairs from "
             rf"{len(rep)} replicate sets; sets of three donors give three pairs). Tissue pairs: same cell type and "
             rf"donor, different tissue ({counts['tissue']} pairs). Cell-type pairs: same tissue and donor, different "
             rf"cell type ({counts['cell type']} pairs, summarised by tissue and donor; a tissue with $k$ cell types "
             r"from one donor gives $k(k-1)/2$ pairs). Group IDs refer to S\ref{tab:ts-groups} Table.")
    with open(f"{a.dir}/S_table_TS_pairs.tex", "w") as fh:
        fh.write(longtable(r"p{0.40\linewidth} p{0.42\linewidth} l", r"Held fixed & Compared & Groups",
                           cap_p, "tab:ts-pairs", pblocks))

    # ---------------- SI figure (drawn at printed size) ----------------
    FS = a.font                       # axis labels, legend
    FS_CELL = FS - 0.5                # donor numbers in boxes (shrunk, down to FS_CELL_MIN, only if a box is too narrow)
    FS_CELL_MIN = 5.0                 # only the few boxes with three donors or two-digit pairs get this small
    plt.rcParams.update({"font.size": FS})
    rows = S.drop_duplicates(["compartment", "cell_type"])[["compartment", "cell_type"]].reset_index(drop=True)
    ylabels = [r.cell_type if a.full_labels else short_label(r.cell_type) for r in rows.itertuples()]
    # columns: tissues by number of groups; ties in order of first appearance (the same with every pandas version)
    cnt = S.tissue.value_counts()
    tissues = sorted(cnt.index, key=lambda t: (-cnt[t], list(S.tissue).index(t)))
    row_h = max(0.14, FS * 1.3 / 72)   # inches per row (8 pt labels: 0.144 in)

    fig = plt.figure(figsize=(a.width, 4))

    def text_size(s, fs, weight="normal"):
        t = fig.text(0, 0, s, fontsize=fs, fontweight=weight)
        bb = t.get_window_extent(fig.canvas.get_renderer())
        t.remove()
        return bb.width / fig.dpi, bb.height / fig.dpi

    lab_w = max(text_size(l, FS)[0] for l in ylabels) + 0.06
    top_h = max(text_size(nice(t), FS)[0] for t in tissues) + 0.08   # tissue labels rotated 90 degrees
    bot_h = 0.32                                                        # legend
    grid_w = a.width - lab_w - 0.02
    cw = grid_w / len(tissues)                                          # inches per tissue column
    H = top_h + len(rows) * row_h + bot_h
    fig.set_size_inches(a.width, H)
    ax = fig.add_axes([lab_w / a.width, bot_h / H, grid_w / a.width, len(rows) * row_h / H])

    for i, r in enumerate(rows.itertuples()):
        ax.axhline(i, color=GRID, lw=0.4, zorder=0)
        for j, tis in enumerate(tissues):
            v = S[(S.cell_type == r.cell_type) & (S.tissue == tis)]
            if not len(v):
                continue
            col = COMP_COLOR.get(r.compartment, MUTED)
            multi = len(v) > 1
            ax.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, fc=col, alpha=0.45 if multi else 0.18,
                                   ec=col if multi else "none", lw=1.0, zorder=2))
            s = ",".join(str(n) for n in sorted(v.donor.map(dnum)))
            weight = "bold" if multi else "normal"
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
    for comp in [c for c in COMP if c in set(S.compartment)]:
        ax.add_patch(Rectangle((0, 0), 0, 0, fc=COMP_COLOR[comp], alpha=0.45, ec=COMP_COLOR[comp], label=comp))
    ax.legend(loc="upper center", frameon=False, fontsize=FS, bbox_to_anchor=(0.5, -0.003), ncol=4,
              handlelength=1.2, columnspacing=1.5, borderaxespad=0.2)
    fig.savefig(f"{a.dir}/SI_fig_TS.pdf", bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)

    # donor key and label abbreviations go in the caption (journal font size) instead of in the figure
    keytxt = "; ".join(f"{r.n}, {r.sex}{int(r.age)}" for r in donors.itertuples())
    abbr = ("" if a.full_labels else
            r" Cell-type labels are shortened in the figure (CD4+/CD8+ = cd4-/cd8-positive, $\alpha\beta$ = "
            r"alpha-beta); full labels are in S\ref{tab:ts-groups} Table.")
    cap_f = (rf"\textbf{{Tabula Sapiens groups and how they are compared.}} Rows: cell types (Cell Ontology label, "
             rf"coloured by compartment); columns: tissues. A box marks at least one group, i.e.\ at least 1000 cells "
             rf"of that cell type in that tissue from one donor; the numbers in the box are the donors (TSP$n$; "
             rf"{len(donors)} donors, given as number, sex and age: {keytxt}). Bold, outlined boxes: the same cell "
             rf"type and tissue in two or three donors ({len(rep)} replicate sets, giving the {counts['donor']} donor "
             rf"pairs). Groups in the same row sharing a donor number give tissue pairs ({counts['tissue']}); groups "
             rf"in the same column sharing a donor number give cell-type pairs ({counts['cell type']}). All groups: "
             rf"{len(S)} (S\ref{{tab:ts-groups}} Table); pairs: S\ref{{tab:ts-pairs}} Table.{abbr}")
    with open(f"{a.dir}/SI_fig_TS_caption.tex", "w") as fh:
        fh.write("\n".join([r"\begin{figure}[!ht]", r"\centering",
                            r"\includegraphics{SI_fig_TS.pdf}",   # natural size: fonts print at their set size
                            rf"\caption{{{cap_f}}}", r"\label{fig:ts-groups}", r"\end{figure}", ""]))

    print(f"groups: {len(S)} (G1-G{len(S)}), {len(donors)} donors; pairs: "
          + ", ".join(f"{lv} {n}" for lv, n in counts.items()))
    print(f"figure: {a.width:.2f} x {H:.2f} in at {FS:g} pt labels")
    print(f"wrote {a.dir}/S_table_TS_groups.tex/.csv, S_table_TS_pairs.tex/.csv, SI_fig_TS.pdf, "
          "SI_fig_TS_caption.tex")


if __name__ == "__main__":
    main()
