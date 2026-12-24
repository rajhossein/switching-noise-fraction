#!/usr/bin/env python3
"""
si_figure_TMS.py -- SI figure and tables for Tabula Muris Senis, in the same style as the Tabula Sapiens ones.

Reads (written by main_figure_TMS.py)
  analysis_TMS/TMS_group_summary.csv      all fitted groups (grouping = age | mouse)
  analysis_TMS/TMS_pair_comparisons.csv   pairs (level = mouse | age | cell type)

Writes (in analysis_TMS/)
  S_table_TMS_groups.tex / .csv   one groups table (IDs G1, ...): part A mice of one age pooled, part B single mice
  S_table_TMS_pairs.tex / .csv    how pairs are formed (mouse, age, cell-type levels)
  SI_fig_TMS.pdf                  cell type x tissue grid: ages sampled, ageing series outlined,
                                  number of single-mouse groups
  SI_fig_TMS_caption.tex          LaTeX figure environment with caption (label fig:tms-groups)

Pooled 10x channels: some 3-month droplet channels were loaded with cells from two mice and carry a combined
mouse ID such as 3-M-7/8. Such a channel cannot be split by mouse, so
  * a "single-mouse" group whose mouse ID contains "/" is dropped from Part B (with any pair that uses it), and
  * the number of mice in an age-pooled group is counted with combined IDs split into their mice
    (3-M-7/8 -> 3-M-7, 3-M-8), so a pool that overlaps another ID is not double- or under-counted.
Both are reported on stdout.

The figure is drawn at its final printed size, in the same style as every other figure of the manuscript
(Arial; 8 pt labels; supporting-information figures 6.3 in wide), so the font sizes are the sizes on the
printed page. The caption file includes it at natural size (no width= option) so LaTeX does not rescale it.

Usage:  python si_figure_TMS.py [--dir analysis_TMS] [--width 6.3] [--font 8] [--full-labels]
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

COMP = ["immune", "stromal", "endothelial", "epithelial"]
COMP_COLOR = {"immune": "#2a78d6", "stromal": "#eb6834", "endothelial": "#1baf7a", "epithelial": "#eda100"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
SEX = {"male": "M", "female": "F", "female;male": "F+M", "male;female": "F+M"}


def tex(s):
    s = str(s)
    for a, b in [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", " "), ("#", r"\#")]:
        s = s.replace(a, b)
    return s


def plural(n, word):
    return f"{n} {word}" + ("" if n == 1 else "s")


def mo(a):
    return f"{a} month" if int(a) == 1 else f"{a} months"


def nice(t):
    return str(t).replace("_", " ")


def short_label(s):
    """Compact Cell Ontology label for the figure axis (tables keep the full label)."""
    s = re.sub(r"\bcd(\d)-positive", r"CD\1+", str(s))
    s = s.replace("+, alpha-beta", "+ αβ").replace("alpha-beta", "αβ")
    s = re.sub(r"\bnk\b", "NK", s)
    return s


def is_pool(mouse_id):
    """Combined mouse ID of a channel loaded with several mice, e.g. 3-M-7/8."""
    return "/" in str(mouse_id)


def expand_mice(s):
    """Set of individual mice in a mouse-ID list; combined IDs (3-M-7/8) are split into 3-M-7 and 3-M-8."""
    out = set()
    for tok in re.split(r"[;,|\s]+", str(s)):
        if not tok or tok.lower() == "nan":
            continue
        m = re.match(r"^(.*?)(\d+(?:/\d+)+)$", tok)
        out |= {m.group(1) + n for n in m.group(2).split("/")} if m else {tok}
    return out


def comp_order(df):
    df = df.copy()
    df["_c"] = df.compartment.map({c: i for i, c in enumerate(COMP)}).fillna(len(COMP))
    return df


def longtable(colspec, header, caption, label, blocks):
    out = [rf"\begin{{longtable}}{{{colspec}}}", rf"\caption{{{caption}}}\label{{{label}}}\\",
           r"\toprule", header + r" \\", r"\midrule", r"\endfirsthead",
           r"\toprule", header + r" \\", r"\midrule", r"\endhead"]
    ncol = header.count("&") + 1
    for title, rows in blocks:
        if title and not rows:                                   # part header
            out.append(rf"\multicolumn{{{ncol}}}{{l}}{{\textbf{{{title}}}}} \\")
        elif title:
            out.append(rf"\multicolumn{{{ncol}}}{{l}}{{\textit{{{title}}}}} \\")
        out += [" & ".join(r) + r" \\" for r in rows]
    out += [r"\bottomrule", r"\end{longtable}", ""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="analysis_TMS")
    ap.add_argument("--width", type=float, default=6.3,
                    help="printed figure width in inches (default 6.3, as all SI figures)")
    ap.add_argument("--font", type=float, default=8.0, help="axis-label font size in points (as printed)")
    ap.add_argument("--full-labels", action="store_true", help="do not abbreviate cell-type labels in the figure")
    a = ap.parse_args()
    S = pd.read_csv(f"{a.dir}/TMS_group_summary.csv", dtype={"donor": str})
    C = pd.read_csv(f"{a.dir}/TMS_pair_comparisons.csv")

    # ---------------- pooled channels ----------------
    # Part B is defined as single mice: drop groups whose mouse ID is a combined (pooled) ID.
    pooled = (S.grouping == "mouse") & S.donor.map(is_pool)
    if pooled.any():
        drop = S[pooled]
        print(f"dropped {len(drop)} 'single-mouse' groups with a pooled mouse ID:")
        for r in drop.itertuples():
            print(f"  {r.group}: {nice(r.tissue)}, {r.cell_type}, {r.donor}")
        bad = C.group_a.isin(drop.group) | C.group_b.isin(drop.group)
        if bad.any():
            print(f"WARNING: {int(bad.sum())} pairs used these groups and were dropped too -- "
                  "re-run main_figure_TMS.py so the pair statistics match")
        C = C[~bad]
        S = S[~pooled]

    # ---------------- group IDs ----------------
    SA = comp_order(S[S.grouping == "age"]).sort_values(["_c", "cell_type", "tissue", "age_m"])
    SM = comp_order(S[S.grouping == "mouse"]).sort_values(["_c", "cell_type", "tissue", "age_m", "donor"])

    # number of mice in age-pooled groups, with combined IDs split into their mice
    pool_note = ""
    if "mice" in SA.columns:
        has_ids = SA.mice.notna()
        n_ids = SA.mice.map(lambda s: len(expand_mice(s)))
        has_pool = SA.mice.map(lambda s: any(is_pool(t) for t in re.split(r"[;,|\s]+", str(s))))
        changed = has_ids & (n_ids != SA.n_mice)
        if has_pool.any():
            pool_note = (r" Channels loaded with cells from two mice (combined IDs such as 3-M-7/8) count as "
                         r"two mice in Part A and are not used in Part B.")
            print(f"{int(has_pool.sum())} age-pooled groups include a pooled channel")
        for r, n in zip(SA[changed].itertuples(), n_ids[changed]):
            print(f"  mice count corrected: {nice(r.tissue)}, {r.cell_type}, {mo(r.age_m)}: "
                  f"{int(r.n_mice)} -> {n}  ({r.mice})")
        SA["n_mice"] = n_ids.where(has_ids, SA.n_mice)

    SA["ID"] = [f"G{i}" for i in range(1, len(SA) + 1)]                       # part A: G1 ... Gn
    SM["ID"] = [f"G{i}" for i in range(len(SA) + 1, len(SA) + len(SM) + 1)]    # part B continues
    ageing = set(zip(SA[SA.arms.astype(str).str.contains("ageing")].tissue,
                     SA[SA.arms.astype(str).str.contains("ageing")].cell_type))

    # ---------------- groups table (one table, two parts) ----------------
    rows_csv, blocks = [], []
    blocks.append((f"Part A. Mice of one age pooled ({len(SA)} groups)", []))
    for comp in COMP:
        sa = SA[SA.compartment == comp]
        if len(sa):
            blocks.append((f"{comp.capitalize()} ({plural(len(sa), 'group')})", [
                [r.ID, tex(r.cell_type), tex(nice(r.tissue)), f"{int(r.n_mice)}", SEX.get(r.sex, r.sex),
                 f"{r.age_m}", f"{int(r.n_cells):,}", f"{int(r.genes_used)}"] for r in sa.itertuples()]))
    blocks.append((f"Part B. Single mice ({len(SM)} groups)", []))
    for comp in COMP:
        sm = SM[SM.compartment == comp]
        if len(sm):
            blocks.append((f"{comp.capitalize()} ({plural(len(sm), 'group')})", [
                [r.ID, tex(r.cell_type), tex(nice(r.tissue)), tex(r.donor), SEX.get(r.sex, r.sex), f"{r.age_m}",
                 f"{int(r.n_cells):,}", f"{int(r.genes_used)}"] for r in sm.itertuples()]))
    for d, kind in [(SA, "mice of one age pooled"), (SM, "single mouse")]:
        for r in d.itertuples():
            rows_csv.append(dict(ID=r.ID, grouping=kind, compartment=r.compartment, cell_type=r.cell_type,
                                 tissue=r.tissue, mouse=r.donor if kind == "single mouse" else getattr(r, "mice", ""),
                                 age_months=r.age_m, sex=SEX.get(r.sex, r.sex),
                                 n_mice=int(r.n_mice) if kind != "single mouse" else 1,
                                 ageing_series=(r.tissue, r.cell_type) in ageing,
                                 young_3m=("young" in str(r.arms)) if kind != "single mouse" else r.age_m == 3,
                                 n_cells=r.n_cells, genes_used=r.genes_used))
    pd.DataFrame(rows_csv).to_csv(f"{a.dir}/S_table_TMS_groups.csv", index=False)

    n_mice_total = SM.donor.nunique()
    cap_g = (r"\textbf{Tabula Muris Senis groups analysed.} Each group is one cell type (Cell Ontology label) from "
             r"one tissue, profiled with 10x Genomics 3$'$ v2 chemistry (droplet data), with at least 1000 cells after "
             r"the consortium's quality control. Part A: all mice of one age pooled; kept if the tissue and "
             r"cell type reached 1000 cells at $\ge 3$ ages (ageing series) or at 3 months (young adults, for "
             r"comparison with Tabula Sapiens). Part B: one mouse (consortium mouse ID, age-sex-number; "
             rf"{n_mice_total} mice), for the tissues and cell types of Part A that reached 1000 cells in a single "
             r"mouse. Mice: number of mice pooled (Part A) or mouse ID (Part B)." + pool_note +
             r" Sex: M, F, or F+M when both sexes "
             r"are pooled (21-month mice are all female, 1-, 24- and 30-month mice all male). Age in months. Cells: "
             r"cells in the group. Genes: genes fitted (mean count $\ge 2$, converged). IDs are used in "
             r"S\ref{tab:tms-pairs} Table.")
    with open(f"{a.dir}/S_table_TMS_groups.tex", "w") as fh:
        fh.write(longtable("l l l l c c r r", r"ID & Cell type & Tissue & Mice & Sex & Age & Cells & Genes",
                           cap_g, "tab:tms-groups", blocks))

    # ---------------- pairs table ----------------
    info = pd.concat([SA, SM]).set_index("group")
    prow, blocks = [], []
    lv_rows = []
    cm = C[C.level == "mouse"].copy()
    for r in cm.itertuples():
        x, y = info.loc[r.group_a], info.loc[r.group_b]
        lv_rows.append((x.ID, y.ID, [tex(f"{nice(x.tissue)}: {x.cell_type}, {mo(x.age_m)}"),
                                     tex(f"{x.donor} ({SEX.get(x.sex, x.sex)}) vs {y.donor} ({SEX.get(y.sex, y.sex)})"),
                                     f"{x.ID}--{y.ID}"]))
        prow.append(dict(level="mouse", held_fixed=f"{nice(x.tissue)}: {x.cell_type}, {mo(x.age_m)}",
                         compared=f"{x.donor} vs {y.donor}", group_a=x.ID, group_b=y.ID))
    lv_rows.sort(key=lambda t: (int(t[0][1:]), int(t[1][1:])))
    blocks.append((f"Between mice, same age ({len(cm)} pairs)", [t[2] for t in lv_rows]))

    ca = C[C.level == "age"].copy()
    arow = []
    for (tis, ct), v in pd.DataFrame([dict(tissue=info.loc[r.group_a].tissue, cell_type=info.loc[r.group_a].cell_type)
                                      for r in ca.itertuples()]).groupby(["tissue", "cell_type"]) if len(ca) else []:
        mm = SM[(SM.tissue == tis) & (SM.cell_type == ct)]
        ages = sorted(mm.age_m.unique())
        ids = f"{mm.ID.iloc[0]}--{mm.ID.iloc[-1]}" if len(mm) > 1 else mm.ID.iloc[0]
        arow.append([tex(f"{nice(tis)}: {ct}"),
                     tex(f"{len(mm)} mice at {len(ages)} ages ({', '.join(str(x) for x in ages)} months)"),
                     f"{len(v)} pairs ({ids})"])
    for r in ca.itertuples():
        x, y = info.loc[r.group_a], info.loc[r.group_b]
        prow.append(dict(level="age", held_fixed=f"{nice(x.tissue)}: {x.cell_type}",
                         compared=f"{x.donor} ({x.age_m} m) vs {y.donor} ({y.age_m} m)", group_a=x.ID, group_b=y.ID))
    blocks.append((f"Between ages, single mice ({len(ca)} pairs, summarised by tissue and cell type; "
                   r"every two mice of different age)", arow))

    cc = C[C.level == "cell type"].copy()
    crow = []
    if len(cc):
        key = pd.DataFrame([dict(tissue=info.loc[r.group_a].tissue, age=info.loc[r.group_a].age_m)
                            for r in cc.itertuples()])
        for (tis, age), v in key.groupby(["tissue", "age"]):
            k = SA[(SA.tissue == tis) & (SA.age_m == age)].cell_type.nunique()
            crow.append((len(v), [tex(f"{nice(tis)}, {mo(age)}"), f"{k} cell types", plural(len(v), "pair")]))
        crow = [c for _, c in sorted(crow, key=lambda t: -t[0])]
    for r in cc.itertuples():
        x, y = info.loc[r.group_a], info.loc[r.group_b]
        prow.append(dict(level="cell type", held_fixed=f"{nice(x.tissue)}, {mo(x.age_m)}",
                         compared=f"{x.cell_type} vs {y.cell_type}", group_a=x.ID, group_b=y.ID))
    blocks.append((f"Between cell types, mice of one age pooled ({len(cc)} pairs)", crow))
    pd.DataFrame(prow).to_csv(f"{a.dir}/S_table_TMS_pairs.csv", index=False)

    cap_p = (rf"\textbf{{How pairs of groups are formed (Tabula Muris Senis).}} Two groups are compared only when "
             rf"they differ in exactly one factor. Mouse pairs: single-mouse groups of the same tissue, cell type and "
             rf"age ({len(cm)} pairs). Age pairs: single-mouse groups of the same tissue and cell type at different "
             rf"ages ({len(ca)} pairs; age and sex are partly confounded: 21-month mice are female, 1-, 24- and "
             rf"30-month mice male). Cell-type pairs: age-pooled groups of the same tissue and age, different cell type "
             rf"({len(cc)} pairs, summarised by tissue and age; $k$ cell types give $k(k-1)/2$ pairs). Pairs between "
             r"tissues are not formed: the same cell type is rarely present in two tissues at one age. Group IDs refer "
             r"to S\ref{tab:tms-groups} Table.")
    with open(f"{a.dir}/S_table_TMS_pairs.tex", "w") as fh:
        fh.write(longtable(r"p{0.40\linewidth} p{0.42\linewidth} l", r"Held fixed & Compared & Groups",
                           cap_p, "tab:tms-pairs", blocks))

    # ---------------- SI figure (drawn at printed size, as for Tabula Sapiens) ----------------
    FS = a.font                       # axis labels, legend (8 pt)
    FS_CELL = FS - 0.5                # ages in boxes (7.5 pt; shrunk only if a box is too narrow)
    FS_NOTE = FS - 1.0                # 'n mice' note under the ages (7 pt)
    FS_MIN = 5.0                      # smallest size a box text may be shrunk to
    plt.rcParams.update({"font.size": FS})
    rows = SA.drop_duplicates(["compartment", "cell_type"])[["compartment", "cell_type", "_c"]].reset_index(drop=True)
    ylabels = [r.cell_type if a.full_labels else short_label(r.cell_type) for r in rows.itertuples()]
    # columns: tissues by number of groups; ties in order of first appearance (the same with every pandas version)
    cnt = SA.tissue.value_counts()
    tissues = sorted(cnt.index, key=lambda t: (-cnt[t], list(SA.tissue).index(t)))
    two_lines = len(SM) > 0
    row_h = max(0.26, (FS_CELL + FS_NOTE) * 1.3 / 72) if two_lines else max(0.15, FS * 1.4 / 72)

    fig = plt.figure(figsize=(a.width, 4))

    def text_size(s, fs, weight="normal"):
        t = fig.text(0, 0, s, fontsize=fs, fontweight=weight)
        bb = t.get_window_extent(fig.canvas.get_renderer())
        t.remove()
        return bb.width / fig.dpi, bb.height / fig.dpi

    def fit(s, fs, weight, width):
        while fs > FS_MIN and text_size(s, fs, weight)[0] > width:
            fs -= 0.25
        return fs

    lab_w = max(text_size(l, FS)[0] for l in ylabels) + 0.06
    bot_h = 0.32                                                        # legend
    grid_w = a.width - lab_w - 0.02
    cw = grid_w / len(tissues)                                          # inches per tissue column
    H = len(rows) * row_h + bot_h
    fig.set_size_inches(a.width, H)
    ax = fig.add_axes([lab_w / a.width, bot_h / H, grid_w / a.width, len(rows) * row_h / H])

    for i, r in enumerate(rows.itertuples()):
        ax.axhline(i, color=GRID, lw=0.4, zorder=0)
        for j, tis in enumerate(tissues):
            v = SA[(SA.cell_type == r.cell_type) & (SA.tissue == tis)]
            if not len(v):
                continue
            col = COMP_COLOR.get(r.compartment, MUTED)
            series = (tis, r.cell_type) in ageing
            ages = ",".join(str(x) for x in sorted(v.age_m))
            nm = len(SM[(SM.cell_type == r.cell_type) & (SM.tissue == tis)])
            ax.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84, fc=col, alpha=0.45 if series else 0.18,
                                   ec=col if series else "none", lw=1.0, zorder=2))
            weight = "bold" if series else "normal"
            ax.text(j, i - (0.17 if nm else 0), ages, ha="center", va="center",
                    fontsize=fit(ages, FS_CELL, weight, 0.9 * cw), fontweight=weight, color=INK, zorder=3)
            if nm:
                note = plural(nm, "mouse").replace("mouses", "mice")
                ax.text(j, i + 0.2, note, ha="center", va="center", fontsize=fit(note, FS_NOTE, "normal", 0.9 * cw),
                        color=MUTED, zorder=3)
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
    for comp in [c for c in COMP if c in set(SA.compartment)]:
        ax.add_patch(Rectangle((0, 0), 0, 0, fc=COMP_COLOR[comp], alpha=0.45, ec=COMP_COLOR[comp], label=comp))
    ax.legend(loc="upper center", frameon=False, fontsize=FS, bbox_to_anchor=(0.5, -0.003), ncol=4,
              handlelength=1.2, columnspacing=1.5, borderaxespad=0.2)
    fig.savefig(f"{a.dir}/SI_fig_TMS.pdf", bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)

    # the mouse key and label abbreviations go in the caption (journal font size) instead of in the figure
    mice = SM.drop_duplicates("donor").sort_values(["age_m", "donor"])
    mkey = ", ".join(tex(m.donor) for m in mice.itertuples())
    abbr = ("" if a.full_labels else
            r" Cell-type labels are shortened in the figure (CD4+/CD8+ = cd4-/cd8-positive, $\alpha\beta$ = "
            r"alpha-beta); full labels are in S\ref{tab:tms-groups} Table.")
    n_series = len(ageing)
    n_young = int(SA.arms.astype(str).str.contains("young").sum())
    cap_f = (r"\textbf{Tabula Muris Senis groups and how they are compared.} Rows: cell types (Cell Ontology label, "
             r"coloured by compartment); columns: tissues. A box marks a tissue and cell type with at least one "
             r"age-pooled group (at least 1000 cells of that cell type in that tissue, pooling all mice of one age); "
             r"the numbers in the box are the ages in months at which such a group exists. Bold, outlined boxes: "
             rf"ageing series ({n_series} tissue and cell-type combinations with $\ge 3$ ages); faint boxes: groups "
             rf"analysed only at 3 months ({n_young} age-pooled groups at 3 months in total, used for the comparison "
             rf"with Tabula Sapiens). Grey text: number of single mice with at least 1000 cells of that cell type in "
             rf"that tissue; these single-mouse groups ({len(SM)} groups from {n_mice_total} mice: {mkey}; "
             rf"age-sex-number) give the mouse "
             rf"pairs (two mice of the same age; {len(cm)}) and the age pairs (two mice of different ages; {len(ca)}). "
             rf"Groups in the same column at the same age give cell-type pairs ({len(cc)}). No tissue pairs are "
             r"formed, because the same cell type rarely reaches 1000 cells in two tissues at one age. Sex is "
             r"confounded with age: 21-month mice are female and 1-, 24- and 30-month mice male; only 3- and "
             r"18-month mice include both sexes. Groups: S\ref{tab:tms-groups} Table; pairs: S\ref{tab:tms-pairs} Table."
             + abbr)
    with open(f"{a.dir}/SI_fig_TMS_caption.tex", "w") as fh:
        fh.write("\n".join([r"\begin{figure}[!ht]", r"\centering",
                            r"\includegraphics{SI_fig_TMS.pdf}",   # natural size: fonts print at their set size
                            rf"\caption{{{cap_f}}}", r"\label{fig:tms-groups}", r"\end{figure}", ""]))

    print(f"groups: {len(SA)} age-pooled (G1-G{len(SA)}), {len(SM)} single-mouse (G{len(SA)+1}-G{len(SA)+len(SM)}) from "
          f"{n_mice_total} mice")
    print(f"pairs: mouse {len(cm)}, age {len(ca)}, cell type {len(cc)}")
    print(f"figure: {a.width:.2f} x {H:.2f} in at {FS:g} pt labels")
    print(f"wrote {a.dir}/S_table_TMS_groups.tex/.csv, S_table_TMS_pairs.tex/.csv, SI_fig_TMS.pdf, "
          "SI_fig_TMS_caption.tex")


if __name__ == "__main__":
    main()
