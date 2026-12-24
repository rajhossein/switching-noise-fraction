#!/usr/bin/env python3
"""
go_tertile_enrichment.py -- GO enrichment of f2 tertiles, each group tested on its own, plus the summary figure.

Analysis (for one atlas at a time)
  0. Groups: only groups with at least --min-genes fitted genes (default 800) are analysed.
  For every remaining group (one cell type x tissue x donor) separately:
  1. Rank the group's fitted genes by f2 and split them into tertiles:
     low (0-33rd percentile), mid (33-67th), high (67-100th).
  2. Background = all fitted genes of that same group that carry at least one GO annotation.
  3. One-sided Fisher exact (hypergeometric) test of over-representation of each GO term in each
     tertile; odds ratio with 95% CI.
  4. Benjamini = Benjamini-Hochberg adjusted p within that group and tertile only. Groups are never
     pooled or compared. p-values are computed on the log scale, so log10_p and log10_Benjamini
     stay exact even when p is below ~1e-308 (where p prints as 0).
  5. Only testable terms: --min-size..--max-size annotated genes in the group background (5..500).
  Genes: every gene in the input f2 table with 0 < f2 < 1 is used (i.e. all genes whose fit
  succeeded and was kept upstream); filter the f2 table first if some genes should be excluded.

Term selection (both figures)
  Every term is shown once, in the block of the tertile where it is most often significant, and only if it
  is significant there in >= --min-groups groups (5) and >= --specificity (2) times as often as in either
  other tertile. A tertile without such a term gets no block; a note under the title then gives the most
  frequent term's count and the median number of significant terms per group for that tertile.
  Broad terms (annotated to > --max-k of a group's genes) are left out. Redundant terms are removed by the
  genes that drive the enrichment: the term's genes inside the tertile, in the groups where it is
  significant there. If more than --max-overlap of these are shared with a term already shown, the two are
  redundant and only the one significant in the most groups is kept (ties: the more specific term).
  Families: catch-all families of the group summary listed in --split-families ("tissue-specific") are
  re-split by cell type with the built-in rules.

Figure size
  Both figures are drawn at the size they are printed, so the font sizes in the code are the printed sizes
  (8 pt; L/M/H letters and tick labels 7.5 pt; panel letters 12 pt). Defaults: main figure 7.0 in wide
  (--page-width; PLOS allows up to 7.5 in), supplementary heatmap 6.3 in wide (--supp-width, the manuscript
  text width). Include them at 100 % (no width= option), e.g.
      \\makebox[\\textwidth][c]{\\includegraphics{fig_TS_GO_main.pdf}}
      \\includegraphics{fig_TS_GO_heatmap_supp.pdf}

Main figure (fig_<A>_GO_main.png/.pdf)
  A  Every shown term is three stacked rows, L / M / H = the low, mid and high f2 tertile. Columns = all
     groups pooled, then one column per cell-type family (groups are summarised for display only). Colour =
     the tertile (blue low, purple mid, orange high); shade = fraction of the column's groups in which the
     term is significant (Benjamini < --fdr) in that tertile, from pale (0) to dark (all groups); white = not
     testable in any group of the column. Families with fewer than --min-family-groups (3) groups are pooled
     per compartment into 'other <compartment>'; a family still left with 1-2 groups is marked †. OR under the
     term name = median odds ratio in the term's tertile over the groups where it is significant there.
  B  number of significant terms per group in the low, mid and high tertile (mid = control); only specific
     terms are counted (annotated to <= --max-k of the group's genes), as in panel A.

Supplementary heatmap (fig_<A>_GO_heatmap_supp.png/.pdf)
  One row per shown term (up to --n-terms per tertile); columns = groups by compartment. Every cell is
  split into three strips: top = low, middle = mid, bottom = high f2 tertile. A strip in the tertile
  colour = significant there, its shade = FDR (Benjamini) from pale (just below --fdr) to dark (<= 1e-10);
  light grey = tested, not significant; white cell = not testable. Row labels give low/mid/high = groups
  in which the term is significant, and the median OR. (The per-group counts are panel B of the main
  figure and are not repeated here.)

Species / gene identifiers
  TS   human symbols   -> goa_human.gaf (outdated symbols rescued through NCBI synonyms)
  TMS  mouse symbols   -> mgi.gaf       (same synonym rescue); age-pooled groups only by default
  TMC  mouse lemur: LOC<GeneID> genes -> human ortholog (NCBI gene_orthologs) -> goa_human.gaf;
       genes with a symbol use the human gene of the same symbol (upper case), then synonyms.

Usage (from the repository root; the GO files are in GO_data/)
  python go_tertile_enrichment.py --atlas TS                         # analysis + figure, groups >= 800 genes
  python go_tertile_enrichment.py --atlas TS --min-genes 0           # all groups
  python go_tertile_enrichment.py --atlas TS --plot-only --n-terms 12 # redraw the figure from existing tables
  python go_tertile_enrichment.py --atlas TMS --min-genes 500
  python go_tertile_enrichment.py --atlas TMC --min-genes 300

Outputs (in <atlas analysis dir>/GO_tertiles/, or --out)
  per_group/<group>.csv               one file per group: every tested term x tertile, with counts, OR, 95% CI,
                                      p, Benjamini, significant
  <A>_GO_pergroup_significant.csv     all groups, rows with Benjamini < --fdr (raw), over-represented
  <A>_GO_pergroup_all.csv.gz          all groups, all tested rows
  <A>_GO_group_info.csv               genes per group, testable and significant terms per tertile;
                                      groups below --min-genes are listed as skipped
  <A>_GO_tertile_genes.csv.gz         tertile membership of every gene in every group
  <A>_GO_gene_mapping.csv             how each gene name was mapped to a GO gene
  <A>_GO_term_genes.csv.gz            genes of every tested term (used to remove redundant terms in the figure)
  <A>_GO_run_info.txt                 settings, GO file versions, counts
  fig_<A>_GO_main.png/.pdf            main figure (terms x cell-type families)
  fig_<A>_GO_heatmap_supp.png/.pdf    supplementary heatmap (terms x groups)
"""

import argparse
import gzip
import os
import re
import sys
import textwrap
import time
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy import sparse, stats

ATLASES = {
    "TS":  dict(dir="Tabula_Sapiens/analysis_TS",      genes="TS_gene_f2.csv.gz",  species="human"),
    "TMS": dict(dir="Tabula_Muris_Senis/analysis_TMS", genes="TMS_gene_f2.csv.gz", species="mouse"),
    "TMC": dict(dir="Tabula_Microcebus/analysis_TMC",  genes="TMC_gene_f2.csv.gz", species="lemur"),
}
ASPECT_NS = {"BP": "biological_process", "MF": "molecular_function", "CC": "cellular_component"}
ASPECT_GAF = {"BP": "P", "MF": "F", "CC": "C"}
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
TERTILES = ["low", "mid", "high"]
TAX = {"human": "9606", "mouse": "10090", "lemur": "30608"}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def zopen(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


# ----------------------------------------------------------------------------- GO ontology
def read_obo(path):
    """name, namespace and parents (is_a + part_of) of every non-obsolete term; alt_id -> id."""
    names, ns, parents, alt = {}, {}, defaultdict(set), {}
    cur, in_term = None, False

    def flush(t):
        if t and not t.get("obsolete") and "id" in t:
            names[t["id"]] = t.get("name", "")
            ns[t["id"]] = t.get("namespace", "")
            parents[t["id"]] |= t["par"]
            for a in t["alt"]:
                alt[a] = t["id"]

    with zopen(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("["):
                flush(cur)
                in_term = line == "[Term]"
                cur = {"par": set(), "alt": []} if in_term else None
                continue
            if not in_term or not line or ":" not in line:
                continue
            key, val = line.split(":", 1)
            val = val.strip()
            if key == "id":
                cur["id"] = val
            elif key == "name":
                cur["name"] = val
            elif key == "namespace":
                cur["namespace"] = val
            elif key == "is_obsolete" and val == "true":
                cur["obsolete"] = True
            elif key == "alt_id":
                cur["alt"].append(val)
            elif key == "is_a":
                cur["par"].add(val.split()[0])
            elif key == "relationship" and val.startswith("part_of "):
                cur["par"].add(val.split()[1])
    flush(cur)
    return names, ns, parents, alt


def ancestor_closure(parents, names):
    memo = {}

    def anc(t):
        if t in memo:
            return memo[t]
        out = {t}
        memo[t] = out                       # guards against (non-existent) cycles
        for p in parents.get(t, ()):
            if p in names:
                out |= anc(p)
        return out

    sys.setrecursionlimit(10000)
    for t in names:
        anc(t)
    return memo


def read_gaf(path, aspects, exclude_iea, alt):
    """symbol -> set of directly annotated GO ids (NOT qualifiers dropped)."""
    want = {ASPECT_GAF[a] for a in aspects}
    ann = defaultdict(set)
    n = 0
    with zopen(path) as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[8] not in want or "NOT" in f[3]:
                continue
            if exclude_iea and f[6] == "IEA":
                continue
            ann[f[2]].add(alt.get(f[4], f[4]))
            n += 1
    return ann, n


def read_gene_info(path):
    """official symbols, unique synonym -> symbol, GeneID -> symbol."""
    symbols, syn, gid2sym = set(), defaultdict(set), {}
    with zopen(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            sym = f[2]
            symbols.add(sym)
            gid2sym[f[1]] = sym
            if f[4] != "-":
                for s in f[4].split("|"):
                    syn[s].add(sym)
            if len(f) > 10 and f[10] not in ("-", sym):     # Symbol_from_nomenclature_authority
                syn[f[10]].add(sym)
    syn_unique = {s: next(iter(v)) for s, v in syn.items() if len(v) == 1}
    return symbols, syn_unique, gid2sym


def read_orthologs(path, tax_from, tax_to):
    """GeneID (tax_from) -> GeneID (tax_to) from NCBI gene_orthologs; one-to-one pairs only."""
    pairs = defaultdict(set)
    with zopen(path) as fh:
        for line in fh:
            if tax_from not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            if f[0] == tax_from and f[3] == tax_to:
                pairs[f[1]].add(f[4])
            elif f[3] == tax_from and f[0] == tax_to:
                pairs[f[4]].add(f[1])
    return {k: next(iter(v)) for k, v in pairs.items() if len(v) == 1}


# ----------------------------------------------------------------------------- gene mapping
def build_mapper(species, gene_df, go_data, annotated):
    """Return dict gene name -> GO symbol (None if unmappable) and a mapping table."""
    gi_file = "Mus_musculus.gene_info.gz" if species == "mouse" else "Homo_sapiens.gene_info.gz"
    symbols, syn, gid2sym = read_gene_info(os.path.join(go_data, gi_file))

    def by_symbol(name):
        if name in annotated:
            return name, "symbol"
        s = syn.get(name)
        if s is not None and s in annotated:
            return s, "synonym"
        return None, "unmapped"

    names = gene_df[["Gene"]].drop_duplicates()
    if species == "lemur" and "symbol" in gene_df.columns:
        names = gene_df[["Gene", "symbol"]].drop_duplicates("Gene")
    out = {}
    rows = []
    if species == "lemur":
        orth = read_orthologs(os.path.join(go_data, "gene_orthologs.gz"), TAX["lemur"], TAX["human"])
        log(f"  {len(orth):,} one-to-one lemur -> human orthologs")
        for r in names.itertuples(index=False):
            gene = r.Gene
            sym = getattr(r, "symbol", None)
            sym = sym if isinstance(sym, str) and sym.strip() else None
            hit, how = None, "unmapped"
            m = re.fullmatch(r"LOC(\d+)", gene)
            if m:
                hgid = orth.get(m.group(1))
                if hgid is not None and gid2sym.get(hgid) in annotated:
                    hit, how = gid2sym[hgid], "LOC->human ortholog"
            if hit is None:
                for cand in [sym, gene]:
                    if cand and not re.fullmatch(r"LOC\d+", cand):
                        h, how2 = by_symbol(cand.upper())
                        if h is not None:
                            hit, how = h, "human " + how2
                            break
            out[gene] = hit
            rows.append((gene, hit, how))
    else:
        for gene in names["Gene"]:
            hit, how = by_symbol(gene)
            out[gene] = hit
            rows.append((gene, hit, how))
    return out, pd.DataFrame(rows, columns=["Gene", "go_symbol", "how"])


# ----------------------------------------------------------------------------- scores and tertiles
def tertiles(score):
    """0/1/2 = low/mid/high; ties broken by order so the three sets have (almost) equal sizes."""
    r = pd.Series(score).rank(method="first").to_numpy()
    return np.floor((r - 1) * 3 / len(r)).astype(int)


# ----------------------------------------------------------------------------- statistics
LN10 = np.log(10)


def bh_log(lp):
    """Benjamini-Hochberg adjustment on the log scale: takes natural-log p-values, returns natural-log
    adjusted p-values. Working in logs keeps p-values far below 1e-308 from rounding to 0."""
    lp = np.asarray(lp, float)
    m = len(lp)
    if m == 0:
        return lp
    o = np.argsort(lp)
    adj = lp[o] + np.log(m / np.arange(1, m + 1))
    adj = np.minimum(np.minimum.accumulate(adj[::-1])[::-1], 0.0)
    out = np.empty(m)
    out[o] = adj
    return out


def hypergeom_logsf(a, n, K, m):
    """log P(X >= a) for X ~ Hypergeom(n, K, m), exact even in the far tail (log-sum-exp of the pmf)."""
    lp = stats.hypergeom.logsf(a - 1, n, K, m)
    bad = ~np.isfinite(lp) | (lp < -700)
    for i in np.flatnonzero(bad):
        k = np.arange(a[i], min(K[i], m[i]) + 1)
        lp[i] = np.logaddexp.reduce(stats.hypergeom.logpmf(k, n[i], K[i], m[i])) if len(k) else -np.inf
    return np.minimum(lp, 0.0)


def add_p_columns(df, lp, keys):
    """p, log10_p, Benjamini (BH-adjusted p within `keys`), log10_Benjamini."""
    df["log10_p"] = lp / LN10
    ladj = pd.Series(lp, index=df.index).groupby([df[k] for k in keys]).transform(
        lambda x: pd.Series(bh_log(x.to_numpy()), index=x.index))
    df["log10_Benjamini"] = ladj.to_numpy() / LN10
    df["p"] = np.exp(lp)                       # 0 only when below ~1e-308; use log10_p then
    df["Benjamini"] = np.exp(ladj.to_numpy())
    return df


def per_group_stats(t):
    """t has n, K, m, a per row (one group x tertile x term). Adds Fisher p, OR, 95% CI, Benjamini."""
    n, K, m, a = (t[c].to_numpy(float) for c in ("n", "K", "m", "a"))
    b, c = m - a, K - a
    d = n - m - c
    t["expected"] = m * K / n
    # odds ratio with Haldane-Anscombe correction (+0.5) and Woolf 95% CI (finite with zero cells)
    a5, b5, c5, d5 = a + .5, b + .5, c + .5, d + .5
    lor = np.log(a5 * d5 / (b5 * c5))
    se = np.sqrt(1 / a5 + 1 / b5 + 1 / c5 + 1 / d5)
    t["OR"] = np.exp(lor)
    t["OR_lo"] = np.exp(lor - 1.96 * se)
    t["OR_hi"] = np.exp(lor + 1.96 * se)
    # one-sided over-representation = hypergeometric upper tail = one-sided Fisher exact test
    lp = hypergeom_logsf(a, n, K, m)
    return add_p_columns(t, lp, ["group", "tertile"])


import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                            # noqa: E402
from matplotlib.colors import LinearSegmentedColormap                      # noqa: E402
from matplotlib.lines import Line2D                                        # noqa: E402
from matplotlib.patches import Patch                                       # noqa: E402

matplotlib.rcParams["pdf.fonttype"] = 42      # editable text in the PDF
matplotlib.rcParams["ps.fonttype"] = 42
# PLOS asks for Arial (or Helvetica); Liberation Sans has the same metrics, DejaVu Sans is the last fallback
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
matplotlib.rcParams["mathtext.default"] = "regular"     # f$_2$ in the same font as the text
matplotlib.rcParams["axes.unicode_minus"] = False

# ----------------------------------------------------------------------------- figure
# Figures are drawn at their printed size. All font sizes below are the sizes on the printed page (>= 7.5 pt).
# Include the PDFs at natural size so LaTeX does not shrink them:
#   main figure (7.0 in, wider than the 6.33 in text block):
#       \makebox[\textwidth][c]{\includegraphics{fig_TS_GO_main.pdf}}
#   supplementary heatmap (6.3 in):  \includegraphics{fig_TS_GO_heatmap_supp.pdf}
PAGE_W = 7.0                         # main figure: printed width (inches), --page-width
SUPP_W = 6.3                         # supplementary heatmap: printed width (inches), --supp-width
FS = dict(title=10, panel=12, label=8, small=8, tiny=7.5)
INK, INK2, GRID, SURF = "#0b0b0b", "#3d3c39", "#d9d8d4", "#fcfcfb"
NOT_TESTED = "#ffffff"               # not testable (term outside --min-size..--max-size in that group)
TESTED_NS = "#e6e5e1"                # tested, not significant
TERT_COLORS = {"low": "#2a78d6", "mid": "#6a5bd0", "high": "#d9551f"}
FDR_CAP = 10.0                       # heatmap: FDR shading saturates at 1e-10
SMALL_FAMILY = 2                     # main figure: families with this many groups or fewer are flagged
# gradients per tertile: from "significant in no group" (pale) to "significant in every group" (dark)
TERT_CMAPS = {t: LinearSegmentedColormap.from_list(t, c) for t, c in {
    "low": ["#f2f1ed", "#9ec5f4", "#2a78d6", "#104281"],
    "mid": ["#f2f1ed", "#c9c2f2", "#7a6cd6", "#3b2d94"],
    "high": ["#f2f1ed", "#f6b89d", "#eb6834", "#8a2d0c"]}.items()}
COMP_COLORS = ["#1baf7a", "#eda100", "#e87ba4", "#4a3aa7", "#008300", "#e34948", "#2a78d6", "#eb6834"]


def text_width(s, fs, weight="normal"):
    """Printed width (inches) of the widest line of s at font size fs, measured with the font in use."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextPath
    fp = FontProperties(weight=weight)
    w = [TextPath((0, 0), line, size=fs, prop=fp).get_extents().width for line in s.split("\n") if line.strip()]
    return (max(w) if w else 0.0) / 72


def fit_label(text, width_in, fs, max_lines=2, tail=None, weight="normal"):
    """Word-wrap text into at most max_lines lines no wider than width_in (measured). If it does not fit, words
    are dropped from the end and replaced by '…'. `tail` (e.g. counts) is kept whole at the end of the last line."""
    words = text.split()
    for k in range(len(words), 0, -1):
        toks = words[:k]
        if k < len(words):
            toks = toks[:-1] + [toks[-1].rstrip(",;:") + "…"]
        if tail:
            toks = toks + [tail]
        lines, cur = [], ""
        for w in toks:
            trial = f"{cur} {w}".strip() if w is not tail else f"{cur}  {w}".strip()
            if cur and text_width(trial, fs, weight) > width_in:
                lines.append(cur)
                cur = w
            else:
                cur = trial
        lines.append(cur)
        if len(lines) <= max_lines and all(text_width(x, fs, weight) <= width_in * 1.02 for x in lines):
            return "\n".join(lines)
    return "\n".join(([words[0][:20] + "…"] if words else []) + ([tail] if tail else []))


def wrap_chars(width_in, fontsize):
    """Approximate number of characters of DejaVu Sans that fit in width_in inches."""
    return max(30, int(width_in * 72 / (0.56 * fontsize)))


def compartment_fallback(cell_type):
    c = cell_type.lower()
    if "endothel" in c:
        return "endothelial"
    if any(k in c for k in ["t cell", "b cell", "nk", "macrophage", "monocyte", "plasma", "lymphoid",
                            "thymocyte", "immune", "dendritic", "neutrophil"]):
        return "immune"
    if any(k in c for k in ["fibroblast", "mesenchymal", "smooth muscle", "muscle", "satellite",
                            "stromal", "pericyte"]):
        return "stromal"
    return "epithelial"


def short_group(g, ct_len=24):
    parts = g.split("__")
    if len(parts) >= 4:
        ct = parts[2].replace("_", " ")
        # Cell Ontology capitalisation, as in S1 Table (item 13)
        ct = re.sub(r"\bcd(\d)\b", lambda m: "CD" + m.group(1), ct)
        for pat, rep in [(r"\bb cell", "B cell"), (r"\bt cell", "T cell"), (r"\bnk\b", "NK"),
                         (r"\bdn3\b", "DN3"), (r"\btype ii\b", "type II"), (r"\btype i\b", "type I")]:
            ct = re.sub(pat, rep, ct)
        ct = ct if len(ct) <= ct_len else ct[:ct_len - 2].rstrip() + ".."
        return f"{ct} · {parts[1].replace('_', ' ')} · {parts[3]}"
    return g


def add_flags(d, fdr):
    """significant = Benjamini < fdr and over-represented (works on old and new tables)."""
    col = "significant" if "significant" in d else "significant_raw"
    d["significant_raw"] = d[col].astype(bool)
    d["stable_main"] = d["significant_raw"]      # figures count significant results
    return d


def shift_table(d):
    """per group x term: significance flags per tertile (and the shift of the term's genes, used only
    as a fallback to detect redundant terms when the term-gene table is missing)."""
    a = d.pivot_table(index=["group", "term"], columns="tertile", values="a", aggfunc="first")
    K = d.groupby(["group", "term"])["K"].first()
    s = ((a.get("high", 0) - a.get("low", 0)) / K).rename("shift").to_frame()
    for t in TERTILES:
        x = d[d["tertile"] == t].set_index(["group", "term"])
        s[f"sig_{t}"] = x["significant_raw"].reindex(s.index).fillna(False).astype(bool)
        s[f"stable_{t}"] = x["stable_main"].reindex(s.index).fillna(False).astype(bool)
        lf = x["log10_Benjamini"] if "log10_Benjamini" in x else np.log10(x["Benjamini"].clip(lower=1e-300))
        s[f"mlog_fdr_{t}"] = (-lf).reindex(s.index)                 # -log10 FDR
    return s.reset_index()


def fdr_shade(mlog, fdr):
    """-log10 FDR -> position on the tertile colour ramp: 0.35 (just significant) .. 1 (FDR <= 1e-FDR_CAP)."""
    lo = -np.log10(fdr)
    v = np.clip((mlog - lo) / (FDR_CAP - lo), 0, 1) if np.isfinite(mlog) else 0.0
    return 0.35 + 0.65 * v


def add_median_or(d, sel):
    """Median odds ratio of each shown term in its own tertile, over the groups where it is significant there."""
    sel = sel.copy()
    if "OR" not in d.columns:
        sel["OR"] = np.nan
        return sel
    x = d[d["significant_raw"]]
    med = x.groupby(["term", "tertile"])["OR"].median()
    sel["OR"] = [med.get((t, r), np.nan) for t, r in zip(sel.index, sel["direction"])]
    return sel


def or_text(v):
    return "" if not np.isfinite(v) else f"  · OR {v:.1f}"


def lead_gene_builder(sh, term_genes, tert_sets):
    """Returns f(term, tertile) -> set of (group, gene): the term's genes that sit in that tertile, in the
    groups where the term is significant there. These are the genes that drive the enrichment."""
    if term_genes is None or tert_sets is None:
        return None
    sig = {t: sh[sh[f"stable_{t}"]].groupby("term")["group"].apply(list) for t in TERTILES}
    cache = {}

    def lead(term, t):
        key = (term, t)
        if key not in cache:
            genes = term_genes.get(term, set())
            cache[key] = {(g, x) for g in sig[t].get(term, []) for x in genes & tert_sets.get(g, {}).get(t, set())}
        return cache[key]
    return lead


def pick_terms(d, sh, direction, n_pick, max_k, max_overlap, term_genes, min_groups=5, spec=2.0, lead=None):
    """Terms most often significant in one tertile; broad and redundant terms removed.
    A term is shown in the block of one tertile only if it is significant there in >= min_groups groups and
    at least `spec` times as often as in either other tertile, so every term appears once, in its own tertile.
    Redundancy: two terms are redundant when the genes that drive their enrichment (their genes inside the
    tertile, in the groups where they are significant) overlap by more than max_overlap (overlap coefficient).
    Of redundant terms the one significant in the most groups is kept; ties go to the more specific term
    (fewer annotated genes). Fallbacks: whole-term gene overlap, then correlation of shift profiles."""
    x = d.assign(K_frac=d["K"] / d["n"])
    kf = x.groupby("term")["K_frac"].median()
    kmed = x.groupby("term")["K"].median()
    names = x.groupby("term")["name"].first()
    cnt = sh.groupby("term").agg(n_low=("stable_low", "sum"), n_mid=("stable_mid", "sum"),
                                 n_high=("stable_high", "sum"))
    own = "n_" + direction
    others = cnt[[c for c in ("n_low", "n_mid", "n_high") if c != own]].max(axis=1)
    keep = (cnt[own] >= min_groups) & (cnt[own] >= spec * others) & (kf.reindex(cnt.index) <= max_k)
    cnt = cnt[keep].assign(K=kmed.reindex(cnt[keep].index)).sort_values([own, "K"], ascending=[False, True])
    prof = sh.pivot_table(index="group", columns="term", values="shift").reindex(columns=cnt.index)

    def overlap(t, c):
        if lead is not None:
            a, b = lead(t, direction), lead(c, direction)
        elif term_genes is not None and t in term_genes and c in term_genes:
            a, b = term_genes[t], term_genes[c]
        else:
            with np.errstate(invalid="ignore", divide="ignore"):
                r = prof[c].corr(prof[t])
            return 1.0 if r > 0.75 else 0.0
        return len(a & b) / min(len(a), len(b)) if a and b else 0.0

    chosen = []
    for t in cnt.index:
        hit = [c for c in chosen if overlap(t, c) > max_overlap]
        if not hit:
            if len(chosen) < n_pick:
                chosen.append(t)
            continue
        # redundant with a term already shown: that one is significant in at least as many groups (sorted by
        # count, ties broken towards the more specific term), so it stays the representative
    out = cnt.loc[chosen].drop(columns="K").copy()
    out["name"] = names.reindex(out.index)
    out["direction"] = direction
    return out


SECTION_LABEL = {t: f"terms enriched in\n{t}-f$_2$ genes" for t in ("low", "mid", "high")}   # why the rows were picked


def sections(sel):
    """[(direction, first row index, n rows)] in display order."""
    out, start = [], 0
    for t in TERTILES:
        n = int((sel["direction"] == t).sum())
        if n:
            out.append((t, start, n))
        start += n
    return out


FAMILY_RULES = [("endothel", "endothelial"), ("fibroblast", "fibroblast"), ("smooth muscle", "smooth muscle"),
                ("mesenchymal", "mesenchymal stem"), ("cardiac muscle", "cardiac muscle"),
                ("satellite", "muscle satellite"), ("macrophage", "macrophage"), ("monocyte", "monocyte"),
                ("plasma", "plasma cell"), ("b cell", "B cell"), ("t cell", "T cell"), ("thymocyte", "T cell"),
                ("nk", "NK cell"), ("basal", "basal"), ("keratinocyte", "keratinocyte"),
                ("urothelial", "urothelial"), ("pneumocyte", "pneumocyte"), ("acinar", "acinar"),
                ("duct", "ductal"), ("luminal", "luminal"), ("conjunctival", "ocular surface epithelial"),
                ("corneal", "ocular surface epithelial"), ("enterocyte", "enterocyte"),
                ("hepatocyte", "hepatocyte"), ("kidney", "kidney epithelial")]


def family_fallback(cell_type):
    c = cell_type.lower()
    for key, fam in FAMILY_RULES:
        if key in c:
            return fam
    return cell_type


def group_table(info, adir, A, summary, split_families=("tissue-specific",)):
    """group -> cell type, family, compartment (from the group summary when present), ordered.
    Families listed in split_families (catch-all bins of the summary file) are re-assigned with the built-in
    cell-type rules (FAMILY_RULES)."""
    groups = pd.DataFrame({"group": list(info.index)})
    groups["cell_type"] = (groups["group"].str.split("__").str[2].fillna(groups["group"])
                           .str.replace("_", " "))
    groups["compartment"] = groups["cell_type"].map(compartment_fallback)
    groups["family"] = groups["cell_type"].map(family_fallback)
    summ_path = summary or os.path.join(adir, f"{A}_group_summary.csv")
    if os.path.exists(summ_path):
        s = pd.read_csv(summ_path).drop_duplicates("group").set_index("group")
        for col in ("compartment", "cell_type", "family"):
            if col in s.columns:
                groups[col] = groups["group"].map(s[col]).fillna(groups[col])
    split = {f.strip().lower() for f in split_families if f.strip()}
    catch = groups["family"].str.lower().isin(split)
    groups.loc[catch, "family"] = groups.loc[catch, "cell_type"].map(family_fallback)
    return groups.sort_values(["compartment", "family", "cell_type", "group"]).reset_index(drop=True)


def count_table(d, groups):
    """significant specific terms per group x tertile (broad terms not counted)."""
    keep = d["stable_main"] & (d["specific"] if "specific" in d else True)
    return (d[keep].groupby(["group", "tertile"]).size().unstack(fill_value=0)
            .reindex(index=groups["group"], columns=TERTILES, fill_value=0))


def draw_counts_panel(ax_n, d, groups, median_prefix="", max_k=None):
    """Panel B: number of significant terms per group in each tertile (mid = control). Only specific terms are
    counted (annotated to <= max_k of the group's genes), the same rule that selects the terms shown in panel A,
    so that broad parent terms (e.g. 'response to stimulus') do not inflate the counts."""
    counts = count_table(d, groups)
    rng = np.random.default_rng(0)
    for k, t in enumerate(TERTILES):
        v = counts[t].to_numpy()
        ax_n.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=9, color=TERT_COLORS[t], alpha=0.8,
                     linewidths=0, zorder=4, clip_on=False)
        ax_n.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, color=INK, lw=1.4, zorder=3)
        ax_n.annotate(f"{median_prefix}{np.median(v):g}", xy=(k, 0), xycoords=ax_n.get_xaxis_transform(),
                      xytext=(0, -8), textcoords="offset points", ha="center", va="top", fontsize=FS["small"],
                      color=INK2)
    if not median_prefix:
        ax_n.annotate("median", xy=(-0.65, 0), xycoords=ax_n.get_xaxis_transform(), xytext=(0, -8),
                      textcoords="offset points", ha="right", va="top", fontsize=FS["small"], color=INK2)
    ax_n.set_xticks(range(3))
    ax_n.set_xticklabels(["low", "mid", "high"], fontsize=FS["label"], color=INK)
    for lab, t in zip(ax_n.get_xticklabels(), TERTILES):
        lab.set_color(TERT_COLORS[t])
    ax_n.xaxis.set_ticks_position("top")
    ax_n.tick_params(axis="x", length=0, pad=2)
    ax_n.tick_params(axis="y", labelsize=FS["small"], colors=INK2, length=2)
    ax_n.set_ylabel("significant GO terms per group", fontsize=FS["label"], color=INK2, labelpad=2)
    if max_k is not None:
        ax_n.annotate(f"broad terms\n(> {max_k:.0%} of a group's\ngenes) not counted", xy=(0.5, 0),
                      xycoords="axes fraction", xytext=(0, -22), textcoords="offset points", ha="center",
                      va="top", fontsize=FS["tiny"], color=INK2, style="italic")
    ax_n.set_title("f$_2$ tertile", fontsize=FS["label"], color=INK2, pad=12)
    ax_n.set_xlim(-0.6, 2.6)
    ax_n.set_ylim(bottom=0)
    ax_n.grid(axis="y", color=GRID, lw=0.6)
    ax_n.set_axisbelow(True)
    for sp in ("top", "right", "bottom"):
        ax_n.spines[sp].set_visible(False)
    ax_n.spines["left"].set_color(GRID)
    return counts


def draw_counts_h(ax_n, d, groups, max_k=None):
    """Panel B of the main figure, laid out horizontally under panel A: one row per tertile (low on top),
    one dot per group = number of significant specific terms; black tick = median (number on the right)."""
    counts = count_table(d, groups)
    rng = np.random.default_rng(0)
    for k, t in enumerate(TERTILES):
        v = counts[t].to_numpy()
        y = 2 - k
        ax_n.scatter(v, y + rng.uniform(-0.2, 0.2, len(v)), s=8, color=TERT_COLORS[t], alpha=0.8,
                     linewidths=0, zorder=4, clip_on=False)
        med = np.median(v)
        ax_n.plot([med] * 2, [y - 0.34, y + 0.34], color=INK, lw=1.4, zorder=5)
        ax_n.annotate(f"{med:g}", xy=(1, y), xycoords=("axes fraction", "data"), xytext=(6, 0),
                      textcoords="offset points", ha="left", va="center", fontsize=FS["small"], color=INK)
    ax_n.annotate("median", xy=(1, 2.55), xycoords=("axes fraction", "data"), xytext=(6, 0),
                  textcoords="offset points", ha="left", va="bottom", fontsize=FS["tiny"], color=INK2)
    ax_n.set_yticks([2, 1, 0])
    ax_n.set_yticklabels(["low", "mid", "high"], fontsize=FS["label"])
    for lab, t in zip(ax_n.get_yticklabels(), TERTILES):
        lab.set_color(TERT_COLORS[t])
    ax_n.set_ylim(-0.5, 2.5)
    ax_n.set_xlim(left=0)
    ax_n.tick_params(axis="y", length=0, pad=3)
    ax_n.tick_params(axis="x", labelsize=FS["small"], colors=INK2, length=2)
    ax_n.set_xlabel("significant GO terms per group", fontsize=FS["label"], color=INK2, labelpad=2)
    ax_n.set_ylabel("f$_2$ tertile", fontsize=FS["small"], color=INK2, labelpad=2)
    if max_k is not None:
        ax_n.annotate(f"broad terms (> {max_k:.0%} of a group's genes) not counted", xy=(0, 0),
                      xycoords="axes fraction", xytext=(0, -27), textcoords="offset points", ha="left",
                      va="top", fontsize=FS["tiny"], color=INK2, style="italic")
    ax_n.grid(axis="x", color=GRID, lw=0.6)
    ax_n.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax_n.spines[sp].set_visible(False)
    ax_n.spines["bottom"].set_color(GRID)
    return counts


def label_sections(ax, secs, R, lab_w, fontsize):
    """Section label (terms picked for low / mid / high f2) left of the row labels."""
    for t, start, n_rows in secs:
        ax.annotate(SECTION_LABEL[t], xy=(0, R - start - 0.5 - n_rows / 2), xycoords=("axes fraction", "data"),
                    xytext=(-(lab_w - 0.2) * 72, 0), textcoords="offset points", rotation=90,
                    ha="center", va="center", fontsize=fontsize, color=TERT_COLORS[t], weight="bold")


def section_gaps(ax, secs, R):
    for _, start, _n in secs[1:]:
        ax.axhline(R - start - 0.5, color="white", lw=5, zorder=5)


def tertile_colorbars(fig, X, Y, x0, y0, fdr, bar_w=1.15, step=1.45, text_w=None):
    """Three small colour bars (low, mid, high): shade = fraction of groups significant."""
    for k, t in enumerate(TERTILES):
        cax = fig.add_axes([X(x0 + k * step), Y(y0), X(bar_w), Y(0.09)])
        cb = matplotlib.colorbar.ColorbarBase(cax, cmap=TERT_CMAPS[t], orientation="horizontal",
                                              norm=matplotlib.colors.Normalize(0, 1))
        cb.set_ticks([0, 0.5, 1])
        cb.set_ticklabels(["0", "50%", "100%"])
        cb.ax.tick_params(labelsize=FS["small"], colors=INK2, length=2)
        cb.outline.set_visible(False)
        cax.set_title(f"{t} f$_2$ tertile", fontsize=FS["small"], color=TERT_COLORS[t], pad=2)
    txt = (f"shade = fraction of groups in which the term is significant in that tertile "
           f"(FDR < {fdr:g}); white = not testable")
    if text_w:
        txt = textwrap.fill(txt, wrap_chars(text_w, FS["small"]))
    fig.text(X(x0), Y(y0 + 0.36), txt, fontsize=FS["small"], color=INK2, va="bottom", linespacing=1.15)


def empty_note(d, sh, sel, groups, min_groups, spec):
    """Sentence for every tertile without a shown term, e.g. the mid tertile."""
    G = len(groups)
    med = count_table(d, groups).median()
    cnt = sh.groupby("term")[[f"stable_{t}" for t in TERTILES]].sum()
    if "specific" in d:                                   # same breadth rule as the shown terms
        spec_terms = d.groupby("term")["specific"].mean() >= 0.5
        cnt = cnt[spec_terms.reindex(cnt.index).fillna(False).to_numpy()]
    out = []
    for t in TERTILES:
        if (sel["direction"] == t).any():
            continue
        mx = int(cnt[f"stable_{t}"].max()) if len(cnt) else 0
        out.append(f"{t} f$_2$ tertile: no GO term is specifically and recurrently enriched (most frequent term "
                   f"significant in {mx} of {G} groups; median {med[t]:g} significant terms per group)")
    return "\n".join(out)


def wrap_note(note, width_in, fontsize):
    w = wrap_chars(width_in, fontsize)
    return "\n".join(textwrap.fill(line, w) for line in note.split("\n"))


def merge_small_families(groups, min_family):
    """Main figure only: families with fewer than min_family groups are pooled per compartment into
    'other <compartment>' (kept under their own name if they would be alone there)."""
    if min_family <= 1:
        return groups
    g = groups.copy()
    size = g.groupby("family")["group"].transform("size")
    small = size < min_family
    n_small = g[small].groupby("compartment")["family"].transform("nunique")
    pool = small & n_small.reindex(g.index).fillna(0).gt(1)
    g.loc[pool, "family"] = "other " + g.loc[pool, "compartment"]
    g["_other"] = g["family"].str.startswith("other ")
    return g.sort_values(["compartment", "_other", "family", "cell_type", "group"]).drop(columns="_other") \
            .reset_index(drop=True)


def make_main_figure(A, godir, d, sh, groups, sel, min_genes, fdr, note="", max_k=None, min_family=3):
    """Terms x cell-type families. Every term is three stacked rows (L, M, H = low, mid, high f2 tertile);
    shade of the tertile colour = fraction of the family's groups in which the term is significant in that
    tertile. The first block pools all groups. Groups are only summarised for display.
    Drawn at print size: PAGE_W inches wide, all text >= 7.5 pt."""
    groups = merge_small_families(groups, min_family)
    fams = groups.drop_duplicates("family")[["family", "compartment"]].reset_index(drop=True)
    nfam = groups.groupby("family").size()
    comps = list(dict.fromkeys(groups["compartment"]))
    ccol = {c: COMP_COLORS[i % len(COMP_COLORS)] for i, c in enumerate(comps)}
    shf = sh.merge(groups[["group", "family"]], on="group")
    blocks = [("all groups", None, len(groups))] + \
             [(f, c, int(nfam[f])) for f, c in zip(fams["family"], fams["compartment"])]
    NB, R = len(blocks), len(sel)
    xb = [b + (0.5 if b > 0 else 0) for b in range(NB)]               # extra space after "all groups"
    W = xb[-1] + 1
    fl, fs_s = FS["label"], FS["small"]

    # ---- column labels (wrapped to two lines, rotated 60 degrees): their height sets the top margin
    col_txt, col_few = [], []
    for fam, c, ng in blocks:
        few = c is not None and ng < min(min_family, SMALL_FAMILY + 1)
        col_few.append(few)
        col_txt.append(fit_label(f"{fam} ({ng}){' †' if few else ''}", 1.05, fl, max_lines=2,
                                 weight="bold" if c is None else "normal"))
    rot = np.deg2rad(60)
    col_h = max(text_width(t, fl) * np.sin(rot) + t.count("\n") * fl * 1.2 / 72 * np.cos(rot) for t in col_txt)
    col_h += 0.12

    # ---- layout (inches, at print size)
    fig_w = PAGE_W
    lab_w = 2.2                     # term names (right-aligned, up to two lines)
    lmh_w = 0.16                    # L / M / H letters
    or_w = 0.38                     # median OR column right of the heat map
    hm_w = fig_w - lab_w - lmh_w - or_w - 0.04
    rh = 0.34                       # term height (three strips of 0.113 in = 8.2 pt)
    strip_h = 0.1
    leg_h = 1.78                    # bottom band: legends (left) and panel B (right)
    hm_h = rh * R
    fig_h = leg_h + 0.08 + hm_h + 0.05 + strip_h + col_h + 0.05
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    X = lambda inch: inch / fig_w          # noqa: E731
    Y = lambda inch: inch / fig_h          # noqa: E731
    hm_x0, hm_y0 = lab_w + lmh_w, leg_h + 0.08
    ax = fig.add_axes([X(hm_x0), Y(hm_y0), X(hm_w), Y(hm_h)])
    ax_s = fig.add_axes([X(hm_x0), Y(hm_y0 + hm_h + 0.05), X(hm_w), Y(strip_h)])
    fig.text(X(0.02), Y(fig_h - 0.04), "A", fontsize=FS["panel"], weight="bold", color=INK, va="top")

    for i, (term, r) in enumerate(sel.iterrows()):
        y = R - 1 - i
        x_ = shf[shf["term"] == term]
        for b, (fam, _c, ng) in enumerate(blocks):
            z = x_ if fam == "all groups" else x_[x_["family"] == fam]
            for k, t in enumerate(TERTILES):                # top L, middle M, bottom H
                fc = NOT_TESTED if z.empty else TERT_CMAPS[t](z["stable_" + t].sum() / ng)
                ax.add_patch(plt.Rectangle((xb[b], y + 0.5 - (k + 1) / 3), 1, 1 / 3, facecolor=fc,
                                           edgecolor="white", lw=0.3))
            ax.add_patch(plt.Rectangle((xb[b], y - 0.5), 1, 1, fill=False, edgecolor="white", lw=1.2))
    ax.set_xlim(-0.05, W + 0.05)
    ax.set_ylim(-0.5, R - 0.5)
    secs = sections(sel)
    section_gaps(ax, secs, R)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    # term names (left), L/M/H letters, median OR (right)
    for i, (_, r) in enumerate(sel.iterrows()):
        y = R - 1 - i
        ax.annotate(fit_label(r["name"], lab_w - 0.1, fl, max_lines=2), xy=(0, y), xycoords=("axes fraction", "data"),
                    xytext=(-(lmh_w * 72 + 2), 0), textcoords="offset points", ha="right", va="center",
                    fontsize=fl, color=INK, linespacing=1.05)
        for k, t in enumerate(TERTILES):
            ax.annotate("LMH"[k], xy=(0, y + 0.5 - (k + 0.5) / 3), xycoords=("axes fraction", "data"),
                        xytext=(-3, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=FS["tiny"], color=TERT_COLORS[t], weight="bold")
        if np.isfinite(r["OR"]):
            ax.annotate(f"{r['OR']:.1f}", xy=(1, y + 0.5 - (TERTILES.index(r["direction"]) + 0.5) / 3),
                        xycoords=("axes fraction", "data"), xytext=(5, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=fl, color=TERT_COLORS[r["direction"]])
    if sel["OR"].notna().any():
        ax.annotate("OR", xy=(1, R - 0.5), xycoords=("axes fraction", "data"), xytext=(5, 3),
                    textcoords="offset points", ha="left", va="bottom", fontsize=fl, color=INK2, weight="bold")

    # block labels + compartment strip on top
    ax_s.set_xlim(-0.05, W + 0.05)
    ax_s.set_ylim(0, 1)
    ax_s.set_axis_off()
    for b, (fam, c, ng) in enumerate(blocks):
        ax_s.add_patch(plt.Rectangle((xb[b], 0), 1, 1, facecolor=ccol[c] if c else "#a3a29c",
                                     edgecolor="white", lw=1.2))
        ax_s.text(xb[b] + 0.35, 1.5, col_txt[b], rotation=60, ha="left", va="bottom", fontsize=fl,
                  color=INK2 if col_few[b] else INK, style="italic" if col_few[b] else "normal",
                  weight="bold" if c is None else "normal", rotation_mode="anchor", linespacing=1.05)

    # ---- bottom band, right: panel B
    bx0 = 3.75
    bw = fig_w - bx0 - 0.52
    ax_n = fig.add_axes([X(bx0), Y(0.5), X(bw), Y(0.98)])
    fig.text(X(bx0 - 0.82), Y(leg_h - 0.02), "B", fontsize=FS["panel"], weight="bold", color=INK, va="top")
    draw_counts_h(ax_n, d, groups, max_k=max_k)

    # ---- bottom band, left: notes, colour bars, compartments
    left_w = bx0 - 1.05
    y = leg_h - 0.06
    notes = []
    if sel["OR"].notna().any():
        notes.append("OR: median odds ratio in the term's tertile, over the groups where it is significant")
    if any(col_few):
        notes.append("† 1–2 groups only: shade can only be 0, 50 or 100%")
    if notes:
        txt = "\n".join(fit_label(n, left_w, fs_s, max_lines=3) for n in notes)
        fig.text(X(0.05), Y(y), txt, fontsize=fs_s, color=INK2, va="top", linespacing=1.15)
        y -= (txt.count("\n") + 1) * fs_s * 1.18 / 72 + 0.1
    txt = fit_label(f"shade: fraction of the column's groups in which the term is significant in that tertile "
                    f"(FDR < {fdr:g}); white: not testable", left_w, fs_s, max_lines=3)
    fig.text(X(0.05), Y(y), txt, fontsize=fs_s, color=INK2, va="top", linespacing=1.15)
    y -= (txt.count("\n") + 1) * fs_s * 1.18 / 72 + 0.2
    step = left_w / 3 + 0.02
    bar_w = step - 0.32
    for k, t in enumerate(TERTILES):
        cax = fig.add_axes([X(0.08 + k * step), Y(y - 0.09), X(bar_w), Y(0.09)])
        cb = matplotlib.colorbar.ColorbarBase(cax, cmap=TERT_CMAPS[t], orientation="horizontal",
                                              norm=matplotlib.colors.Normalize(0, 1))
        cb.set_ticks([0, 0.5, 1])
        cb.set_ticklabels(["0", "50%", "100%"])
        cb.ax.tick_params(labelsize=FS["tiny"], colors=INK2, length=2, pad=1)
        cb.outline.set_visible(False)
        cax.set_title(f"{t} f$_2$ tertile", fontsize=fs_s, color=TERT_COLORS[t], pad=2)
    lax = fig.add_axes([X(0.02), Y(0.0), X(left_w + 0.1), Y(0.32)])
    lax.set_axis_off()
    lax.legend(handles=[Patch(facecolor=ccol[c], label=c) for c in comps], loc="lower left",
               bbox_to_anchor=(0.0, 0.0), ncol=len(comps) if len(comps) <= 4 else 3, frameon=False,
               fontsize=fs_s, title=f"compartment (groups with ≥ {min_genes} genes)", title_fontsize=fs_s,
               handlelength=0.9, columnspacing=0.7, handletextpad=0.35, alignment="left", borderaxespad=0.1)

    out = os.path.join(godir, f"fig_{A}_GO_main")
    fig.savefig(out + ".png", dpi=300)
    fig.savefig(out + ".pdf")
    plt.close(fig)
    log(f"main figure -> {out}.png/.pdf  ({len(fams)} cell-type families; {fig_w:.2f} x {fig_h:.2f} in)")


def make_figure(A, adir, godir, d, info, summary, min_genes, n_terms, n_main, n_mid, max_k, max_overlap, fdr, pre,
                min_groups=5, spec=2.0, split_families=("tissue-specific",), min_family=3):
    """Main figure (terms x cell-type families) and supplementary heatmap (terms x groups)."""
    d = add_flags(d.copy(), fdr)
    d["specific"] = (d["K"] / d["n"]) <= max_k              # broad parent terms are not counted or shown
    sh = shift_table(d)
    tg_path = pre + "term_genes.csv.gz"
    term_genes = None
    if os.path.exists(tg_path):
        tg = pd.read_csv(tg_path)
        term_genes = {t: set(g) for t, g in tg.groupby("term")["gene"]}
    tert_sets = None
    tt_path = pre + "tertile_genes.csv.gz"
    if os.path.exists(tt_path):
        tt = pd.read_csv(tt_path, usecols=["group", "go_symbol", "tertile"]).dropna()
        tert_sets = {g: {t: set(x) for t, x in gg.groupby("tertile")["go_symbol"]} for g, gg in tt.groupby("group")}
    lead = lead_gene_builder(sh, term_genes, tert_sets)

    groups = group_table(info, adir, A, summary, split_families)
    comps = list(dict.fromkeys(groups["compartment"]))
    ccol = {c: COMP_COLORS[i % len(COMP_COLORS)] for i, c in enumerate(comps)}
    G = len(groups)

    sel_main = pd.concat([pick_terms(d, sh, "low", n_main, max_k, max_overlap, term_genes, min_groups, spec, lead),
                          pick_terms(d, sh, "mid", n_mid, max_k, max_overlap, term_genes, min_groups, spec, lead),
                          pick_terms(d, sh, "high", n_main, max_k, max_overlap, term_genes, min_groups, spec, lead)])
    sel_main = add_median_or(d, sel_main)
    make_main_figure(A, godir, d, sh, groups, sel_main, min_genes, fdr, "", max_k, min_family)
    log("  " + (empty_note(d, sh, sel_main, groups, min_groups, spec).replace("$_2$", "2") or "every tertile has terms"))

    sel = pd.concat([pick_terms(d, sh, "low", n_terms, max_k, max_overlap, term_genes, min_groups, spec, lead),
                     pick_terms(d, sh, "mid", n_mid, max_k, max_overlap, term_genes, min_groups, spec, lead),
                     pick_terms(d, sh, "high", n_terms, max_k, max_overlap, term_genes, min_groups, spec, lead)])
    sel = add_median_or(d, sel)
    R = len(sel)
    secs = sections(sel)
    cell = sh.set_index(["term", "group"])
    fl, fs_s = FS["label"], FS["small"]

    # ---- layout (inches, at print size: SUPP_W wide, portrait). Row labels on the left; the legends sit in the
    #      empty corner under the row labels (next to the rotated column labels) and the compartment key in the
    #      corner above them, so they cost no extra height.
    fig_w = SUPP_W
    lab_w = 2.15
    cw = (fig_w - lab_w - 0.06) / G                          # column width
    col_fs = float(np.clip(cw * 72 * 1.0, 6.0, fl))          # column labels: as large as the spacing allows
    xlabels = [short_group(g, 22) for g in groups["group"]]
    lab_h = max(text_width(x, col_fs) for x in xlabels) + 0.12
    rh = 0.255                                               # row height (three strips of 0.085 in)
    bar_h, strip_h = 0.36, 0.09
    leg_need = 2.3                                           # legends under the row labels
    bottom = max(lab_h, leg_need)
    hm_w, hm_h = cw * G, rh * R
    fig_h = bottom + hm_h + 0.04 + strip_h + 0.06 + bar_h + 0.1
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    X = lambda inch: inch / fig_w          # noqa: E731
    Y = lambda inch: inch / fig_h          # noqa: E731
    hm_y0 = bottom
    ax_hm = fig.add_axes([X(lab_w), Y(hm_y0), X(hm_w), Y(hm_h)])
    ax_c = fig.add_axes([X(lab_w), Y(hm_y0 + hm_h + 0.04), X(hm_w), Y(strip_h)])
    ax_b = fig.add_axes([X(lab_w), Y(hm_y0 + hm_h + 0.04 + strip_h + 0.06), X(hm_w), Y(bar_h)])

    # ---- genes per group
    ng = groups["group"].map(info["genes_annotated"]).to_numpy(float)
    ax_b.bar(np.arange(G), ng, width=0.8, color="#a3a29c")
    ax_b.set_xlim(-0.5, G - 0.5)
    ax_b.set_xticks([])
    ax_b.set_ylabel("genes", fontsize=fs_s, color=INK2, rotation=0, ha="right", va="center", labelpad=2)
    ax_b.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(2))
    ax_b.tick_params(axis="y", labelsize=FS["tiny"], colors=INK2, length=2, pad=1)
    for sp in ("top", "right", "bottom"):
        ax_b.spines[sp].set_visible(False)
    ax_b.spines["left"].set_color(GRID)

    ax_c.imshow([[matplotlib.colors.to_rgb(ccol[c]) for c in groups["compartment"]]],
                aspect="auto", extent=(-0.5, G - 0.5, 0, 1))
    ax_c.set_axis_off()

    # compartment key in the top-left corner (next to the gene bar)
    lax = fig.add_axes([X(0.02), Y(hm_y0 + hm_h + 0.02), X(lab_w - 0.85), Y(bar_h + strip_h + 0.1)])
    lax.set_axis_off()
    lax.legend(handles=[Patch(facecolor=ccol[c], label=c) for c in comps], loc="center left",
               bbox_to_anchor=(0.0, 0.5), ncol=2, frameon=False, fontsize=fs_s, handlelength=0.9,
               columnspacing=0.6, handletextpad=0.3, labelspacing=0.25, borderaxespad=0.0)

    # ---- heatmap: every cell = three strips (top low, middle mid, bottom high f2 tertile);
    #      strip in the tertile colour = significant there, darker = smaller FDR; light grey = tested, not
    #      significant; white = not testable
    ax_hm.set_facecolor(NOT_TESTED)
    for i, (term, r) in enumerate(sel.iterrows()):
        y = R - 1 - i
        for j, g in enumerate(groups["group"]):
            if (term, g) not in cell.index:
                continue
            c = cell.loc[(term, g)]
            for k, t in enumerate(TERTILES):
                fc = TERT_CMAPS[t](fdr_shade(c["mlog_fdr_" + t], fdr)) if c["sig_" + t] else TESTED_NS
                ax_hm.add_patch(plt.Rectangle((j - 0.5, y + 0.5 - (k + 1) / 3), 1, 1 / 3, facecolor=fc,
                                              edgecolor="none"))
            ax_hm.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, fill=False, edgecolor="white", lw=0.5))
    ax_hm.set_xlim(-0.5, G - 0.5)
    ax_hm.set_ylim(-0.5, R - 0.5)
    section_gaps(ax_hm, secs, R)
    labels = []
    for term, r in sel.iterrows():
        tail = f"· {int(r['n_low'])}/{int(r['n_mid'])}/{int(r['n_high'])}"
        if np.isfinite(r["OR"]):
            tail += f" · OR {r['OR']:.1f}"
        labels.append(fit_label(r["name"], lab_w - 0.1, fl, max_lines=2, tail=tail))
    ax_hm.set_yticks(np.arange(R)[::-1])
    ax_hm.set_yticklabels(labels, fontsize=fl, color=INK, linespacing=1.0)
    ax_hm.set_xticks(np.arange(G))
    ax_hm.set_xticklabels(xlabels, rotation=90, fontsize=col_fs, color=INK2)
    ax_hm.tick_params(length=0, pad=2)
    for sp in ax_hm.spines.values():
        sp.set_visible(False)

    # ---- legends in the bottom-left corner (under the row labels)
    lw_ = lab_w - 0.25
    y = bottom - 0.12
    head = fit_label("each cell = one group; strips from top to bottom: low, mid, high f$_2$ tertile",
                     lw_, fs_s, max_lines=3)
    fig.text(X(0.05), Y(y), head, fontsize=fs_s, color=INK2, va="top", linespacing=1.15)
    y -= (head.count("\n") + 1) * fs_s * 1.18 / 72 + 0.08
    kax = fig.add_axes([X(0.02), Y(y - 0.36), X(lw_), Y(0.36)])
    kax.set_axis_off()
    kax.legend(handles=[Patch(facecolor=TESTED_NS, label="tested, not significant"),
                        Patch(facecolor=NOT_TESTED, edgecolor="#a3a29c", lw=0.6, label="not testable")],
               loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=1, frameon=False, fontsize=fs_s,
               handlelength=0.9, handletextpad=0.4, labelspacing=0.25, borderaxespad=0.0)
    y -= 0.36
    fig.text(X(0.05), Y(y), f"significant (FDR < {fdr:g}); shade = FDR", fontsize=fs_s, color=INK2, va="top")
    y -= 0.2
    lo = -np.log10(fdr)
    bx, bwid = 0.48, lw_ - 0.5
    for k, t in enumerate(TERTILES):
        cax = fig.add_axes([X(bx), Y(y - 0.075), X(bwid), Y(0.075)])
        cmap = LinearSegmentedColormap.from_list(t + "_fdr", [TERT_CMAPS[t](v) for v in np.linspace(0.35, 1, 32)])
        cb = matplotlib.colorbar.ColorbarBase(cax, cmap=cmap, orientation="horizontal",
                                              norm=matplotlib.colors.Normalize(lo, FDR_CAP))
        cb.outline.set_visible(False)
        cb.set_ticks([lo, (lo + FDR_CAP) / 2, FDR_CAP])
        if k == 2:
            cb.set_ticklabels([f"{fdr:g}", f"1e-{(lo + FDR_CAP) / 2:.0f}", f"≤1e-{FDR_CAP:.0f}"])
            cb.ax.tick_params(labelsize=FS["tiny"], colors=INK2, length=2, pad=1)
        else:
            cb.ax.tick_params(labelbottom=False, length=2, colors=INK2)
        fig.text(X(bx - 0.06), Y(y - 0.0375), f"{t} f$_2$", fontsize=fs_s, color=TERT_COLORS[t], ha="right",
                 va="center")
        y -= 0.165
    y -= 0.1
    txt = fit_label(f"a/b/c: groups (of {G}) in which the term is significant in the low/mid/high tertile; "
                    "OR: median odds ratio in its own tertile", lw_, fs_s, max_lines=5)
    fig.text(X(0.05), Y(y), txt, fontsize=fs_s, color=INK2, va="top", linespacing=1.15)

    out = os.path.join(godir, f"fig_{A}_GO_heatmap_supp")
    fig.savefig(out + ".png", dpi=300)
    fig.savefig(out + ".pdf")
    plt.close(fig)
    log(f"supplementary heatmap -> {out}.png/.pdf  ({fig_w:.2f} x {fig_h:.2f} in; column labels {col_fs:.1f} pt)")
    for term, r in sel.iterrows():
        log(f"  {r['direction']:4s} significant in low/mid/high {int(r['n_low']):3d}/{int(r['n_mid']):3d}/"
            f"{int(r['n_high']):3d} groups  {r['name']}")
    med = count_table(d, groups).median()
    log("  significant terms per group (median): " + ", ".join(f"{t} {med[t]:g}" for t in TERTILES))


# ----------------------------------------------------------------------------- analysis
def run_enrichment(args, A, gene_file, pre, outdir):
    species = A["species"]
    aspects = [x.strip().upper() for x in args.aspects.split(",")]

    # --- GO
    log("reading GO ontology")
    names, ns, parents, alt = read_obo(os.path.join(args.go_data, "go-basic.obo"))
    anc = ancestor_closure(parents, names)
    keep_ns = {ASPECT_NS[a] for a in aspects}
    gaf = "mgi.gaf.gz" if species == "mouse" else "goa_human.gaf.gz"
    log(f"reading {gaf} ({'+'.join(aspects)}{', no IEA' if args.exclude_iea else ''})")
    direct, n_lines = read_gaf(os.path.join(args.go_data, gaf), aspects, args.exclude_iea, alt)
    annotated = {}
    for sym, terms in direct.items():
        full = set()
        for t in terms:
            full |= anc.get(t, set())
        full = {t for t in full if ns.get(t) in keep_ns and t not in ROOTS}
        if full:
            annotated[sym] = full
    log(f"  {len(annotated):,} annotated genes, {n_lines:,} annotation lines")

    # --- genes and groups (all genes in the f2 table; filter upstream if needed)
    log(f"reading {gene_file}")
    df = pd.read_csv(gene_file)
    if args.atlas == "TMS" and args.tms_grouping != "all" and "grouping" in df.columns:
        df = df[df["grouping"] == args.tms_grouping]
    n0 = len(df)
    df = df[np.isfinite(df["f2"]) & (df["f2"] > 0) & (df["f2"] < 1) & (df["Mean_Obs"] > 0)].copy()
    size = df.groupby("group", sort=False).size()
    all_groups = list(size.index)
    groups = [g for g in all_groups if size[g] >= args.min_genes]
    log(f"  {len(all_groups)} groups, {len(df):,} genes x groups ({n0 - len(df)} rows dropped: f2 outside (0,1)); "
        f"{len(groups)} groups with >= {args.min_genes} genes are analysed")
    if not groups:
        sys.exit("no group passes --min-genes; lower it")
    df = df[df["group"].isin(groups)]

    log("mapping gene names to GO genes")
    gmap, map_tab = build_mapper(species, df, args.go_data, annotated)
    map_tab.to_csv(pre + "gene_mapping.csv", index=False)
    df["go_symbol"] = df["Gene"].map(gmap)
    rate = map_tab["go_symbol"].notna().mean()
    log(f"  {map_tab['go_symbol'].notna().sum():,} / {len(map_tab):,} gene names mapped ({rate:.1%}); "
        + ", ".join(f"{k}: {v}" for k, v in map_tab["how"].value_counts().items()))

    # --- gene x term matrix over the genes of the analysed groups
    universe = sorted(set(df["go_symbol"].dropna()))
    terms = sorted(set().union(*(annotated[s] for s in universe)))
    t_idx = {t: i for i, t in enumerate(terms)}
    u_idx = {s: i for i, s in enumerate(universe)}
    rr, cc = [], []
    for s in universe:
        for t in annotated[s]:
            rr.append(u_idx[s])
            cc.append(t_idx[t])
    M = sparse.csr_matrix((np.ones(len(rr), np.int32), (rr, cc)), shape=(len(universe), len(terms)))
    terms_arr = np.array(terms)
    log(f"  {len(universe):,} genes x {len(terms):,} GO terms")

    # --- every group is tested on its own, against its own genes
    recs, member_rows = [], []
    info_rows = [{"group": g, "genes_fitted": int(size[g]), "skipped": f"< {args.min_genes} genes (--min-genes)"}
                 for g in all_groups if g not in groups]
    for gname in groups:
        sub = df[df["group"] == gname]
        row = {"group": gname, "genes_fitted": len(sub)}
        tert = tertiles(sub["f2"].to_numpy())
        mem = pd.DataFrame({"group": gname, "Gene": sub["Gene"].to_numpy(),
                            "go_symbol": sub["go_symbol"].to_numpy(), "f2": sub["f2"].to_numpy(),
                            "tertile": np.array(TERTILES)[tert], "Mean_Obs": sub["Mean_Obs"].to_numpy()})
        member_rows.append(mem)
        # tested genes: those with a GO annotation; one row per GO gene (highest expression wins)
        tst = (mem.dropna(subset=["go_symbol"]).sort_values("Mean_Obs", ascending=False)
               .drop_duplicates("go_symbol"))
        rows = np.array([u_idx[s] for s in tst["go_symbol"]], dtype=int)
        tk = tst["tertile"].map({t: i for i, t in enumerate(TERTILES)}).to_numpy()
        n = len(rows)
        Ms = M[rows]
        K = np.asarray(Ms.sum(axis=0)).ravel()
        ok = np.flatnonzero((K >= args.min_size) & (K <= args.max_size))
        row.update(genes_annotated=n, terms_testable=len(ok))
        Mok = Ms[:, ok].tocsc()
        for k, tname in enumerate(TERTILES):
            ind = (tk == k).astype(np.int32)
            a = np.asarray(Mok.T @ ind).ravel()
            row[f"n_{tname}"] = int(ind.sum())
            recs.append(pd.DataFrame({"group": gname, "tertile": tname, "term": terms_arr[ok],
                                      "n": n, "K": K[ok], "m": int(ind.sum()), "a": a}))
        info_rows.append(row)

    t = per_group_stats(pd.concat(recs, ignore_index=True))       # Benjamini within group x tertile
    tested_terms = np.unique(t["term"].to_numpy())
    sub_m = M[:, np.array([t_idx[x] for x in tested_terms])].tocoo()
    pd.DataFrame({"term": tested_terms[sub_m.col], "gene": np.array(universe)[sub_m.row]}) \
        .to_csv(pre + "term_genes.csv.gz", index=False)
    t.insert(3, "name", t["term"].map(names))

    # --- tables
    allg = t[["group", "tertile", "term", "name", "n", "K", "m", "a", "expected", "OR", "OR_lo", "OR_hi",
              "p", "Benjamini", "log10_p", "log10_Benjamini"]].copy()
    allg["significant"] = (allg["Benjamini"] < args.fdr) & (allg["a"] > allg["expected"])
    allg = allg.sort_values(["group", "tertile", "log10_p"])
    allg.to_csv(pre + "pergroup_all.csv.gz", index=False, float_format="%.6g")
    allg[allg["significant"]].to_csv(pre + "pergroup_significant.csv", index=False, float_format="%.6g")

    gdir = os.path.join(outdir, "per_group")
    os.makedirs(gdir, exist_ok=True)
    for f in os.listdir(gdir):                       # remove tables of an earlier run
        if f.endswith(".csv"):
            os.remove(os.path.join(gdir, f))
    for gname, gt in allg.groupby("group", sort=False):
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", gname)
        gt.drop(columns="group").to_csv(os.path.join(gdir, f"{safe}.csv"), index=False, float_format="%.6g")

    nsig = allg[allg["significant"]].groupby(["group", "tertile"]).size().unstack(fill_value=0)
    info = pd.DataFrame(info_rows)
    for tname in TERTILES:
        col = nsig[tname] if tname in nsig else pd.Series(dtype=int)
        info[f"sig_{tname}"] = info["group"].map(col).fillna(0).astype(int).where(info["group"].isin(groups))
    info.to_csv(pre + "group_info.csv", index=False)
    pd.concat(member_rows).to_csv(pre + "tertile_genes.csv.gz", index=False, float_format="%.6g")
    n_sig = allg["significant"].groupby(allg["tertile"]).sum()
    log("significant group x term: " + ", ".join(f"{tn} {int(n_sig.get(tn, 0))}" for tn in TERTILES))

    vfile = os.path.join(args.go_data, "VERSIONS.txt")
    with open(pre + "run_info.txt", "w") as fh:
        fh.write(f"atlas {args.atlas}  ({gene_file})\n")
        fh.write(f"settings: {vars(args)}\n")
        if os.path.exists(vfile):
            fh.write(open(vfile).read())
        fh.write(f"groups {len(all_groups)}; analysed (>= {args.min_genes} fitted genes) {len(groups)}; "
                 f"gene names mapped {rate:.1%}; {len(universe)} genes; {len(terms)} GO terms\n")
        fh.write("each group tested separately; background = that group's genes; "
                 "Benjamini = BH-adjusted p within group x tertile\n")
        for tn in TERTILES:
            fh.write(f"{tn:5s} significant group x term {int(n_sig.get(tn, 0)):6d}\n")


# ----------------------------------------------------------------------------- main
def main():
    global PAGE_W, SUPP_W
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", required=True, choices=ATLASES)
    ap.add_argument("--root", default=".", help="repository root (default: .)")
    ap.add_argument("--go-data", default="GO_data", help="folder with the GO and NCBI files (default: GO_data)")
    ap.add_argument("--gene-file", help="override the gene-level f2 file")
    ap.add_argument("--summary", help="override the group summary csv (compartments for the figure)")
    ap.add_argument("--out", help="override the output directory")
    # analysis
    ap.add_argument("--min-genes", type=int, default=800,
                    help="analyse only groups with at least this many fitted genes (default 800; 0 = all)")
    ap.add_argument("--aspects", default="BP", help="comma list of BP, MF, CC (default BP)")
    ap.add_argument("--min-size", type=int, default=5, help="min annotated genes of a term in a group background")
    ap.add_argument("--max-size", type=int, default=500, help="max annotated genes of a term in a group background")
    ap.add_argument("--fdr", type=float, default=0.05, help="Benjamini threshold")
    ap.add_argument("--exclude-iea", action="store_true", help="drop electronic (IEA) annotations")
    ap.add_argument("--tms-grouping", default="age", choices=["age", "mouse", "all"])
    # figure
    ap.add_argument("--plot-only", action="store_true", help="skip the analysis, redraw the figure from the tables")
    ap.add_argument("--no-plot", action="store_true", help="skip the figure")
    ap.add_argument("--page-width", type=float, default=7.0,
                    help="printed width of the main figure in inches (default 7.0; PLOS allows up to 7.5); fonts "
                         "are sized for this width, so include the figure at 100%%")
    ap.add_argument("--supp-width", type=float, default=6.3,
                    help="printed width of the supplementary heatmap in inches (default 6.3 = manuscript text width)")
    ap.add_argument("--n-main-terms", type=int, default=6,
                    help="main figure: terms shown for low f2 and for high f2 (columns = cell-type families)")
    ap.add_argument("--n-mid", type=int, default=4,
                    help="both figures: terms shown for the mid tertile (most often significant there)")
    ap.add_argument("--n-terms", type=int, default=10,
                    help="supplementary heatmap: terms shown for low f2 and for high f2 (columns = groups)")
    ap.add_argument("--split-families", default="tissue-specific",
                    help="figure: comma list of catch-all families in the group summary to re-split by cell type "
                         "with the built-in rules ('' = keep all families as they are)")
    ap.add_argument("--min-family-groups", type=int, default=3,
                    help="main figure: families with fewer groups are pooled into 'other <compartment>' (1 = never)")
    ap.add_argument("--min-groups", type=int, default=5,
                    help="figure: show a term only if significant in its tertile in at least this many groups")
    ap.add_argument("--specificity", type=float, default=2.0,
                    help="figure: ... and at least this many times as often as in either other tertile")
    ap.add_argument("--max-k", type=float, default=0.12,
                    help="figure: leave out broad terms annotated to more than this fraction of a group's genes")
    ap.add_argument("--max-overlap", type=float, default=0.5,
                    help="figure: two terms are redundant when more than this fraction of the genes driving the "
                         "smaller one's enrichment also drive the other's (overlap coefficient)")
    args = ap.parse_args()
    PAGE_W = args.page_width
    SUPP_W = args.supp_width

    A = ATLASES[args.atlas]
    adir = os.path.join(args.root, A["dir"])
    gene_file = args.gene_file or os.path.join(adir, A["genes"])
    outdir = args.out or os.path.join(adir, "GO_tertiles")
    os.makedirs(outdir, exist_ok=True)
    pre = os.path.join(outdir, f"{args.atlas}_GO_")

    if not args.plot_only:
        run_enrichment(args, A, gene_file, pre, outdir)

    if not args.no_plot:
        d = pd.read_csv(pre + "pergroup_all.csv.gz")
        info = pd.read_csv(pre + "group_info.csv")
        if "version" in info:                                  # tables from older runs
            info = info[info["version"] == "raw"]
        info = info[info["group"].isin(d["group"])]
        info = info[info["genes_fitted"] >= args.min_genes].set_index("group")
        d = d[d["group"].isin(info.index)]
        make_figure(args.atlas, adir, outdir, d, info, args.summary, args.min_genes,
                    args.n_terms, args.n_main_terms, args.n_mid, args.max_k, args.max_overlap, args.fdr, pre,
                    args.min_groups, args.specificity, args.split_families.split(","), args.min_family_groups)
    log(f"done -> {outdir}")


if __name__ == "__main__":
    main()
