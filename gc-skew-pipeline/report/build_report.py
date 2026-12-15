#!/usr/bin/env python3
"""
build_report.py - build the coursework report PDF.

    build_report.py -r results -o report.pdf     final report from real results
    build_report.py -o report_draft.pdf          draft, numbers shown as [placeholders]

All numbers in the Results section are read from results/summary.tsv and
results/cross_genome_stats.txt, and Figure 2 is results/fig1_cumulative_skew.png,
so the report always matches the run that produced it.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (Image, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle, KeepTogether)

EPS = 0.02  # tolerance for H2: origin within 2% of genome length of dnaA

# ---- fonts: matplotlib ships DejaVu, which has the maths symbols we need ----
_TTF = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
for name, file in (("Sans", "DejaVuSans.ttf"), ("Sans-Bold", "DejaVuSans-Bold.ttf"),
                   ("Sans-Oblique", "DejaVuSans-Oblique.ttf"),
                   ("Mono", "DejaVuSansMono.ttf")):
    pdfmetrics.registerFont(TTFont(name, str(_TTF / file)))
pdfmetrics.registerFontFamily("Sans", normal="Sans", bold="Sans-Bold",
                              italic="Sans-Oblique", boldItalic="Sans-Bold")

INK = colors.HexColor("#1f1f1f")
BODY = ParagraphStyle("body", fontName="Sans", fontSize=9.2, leading=12.6, textColor=INK,
                      spaceAfter=5)
H1 = ParagraphStyle("h1", parent=BODY, fontName="Sans-Bold", fontSize=15, leading=19, spaceAfter=3)
SUB = ParagraphStyle("sub", parent=BODY, fontSize=8.5, textColor=colors.HexColor("#6b6b6b"),
                     spaceAfter=10)
H2 = ParagraphStyle("h2", parent=BODY, fontName="Sans-Bold", fontSize=10.5, leading=14,
                    spaceBefore=6, spaceAfter=3)
MATH = ParagraphStyle("math", parent=BODY, fontName="Mono", fontSize=7.9, leading=10.6,
                      leftIndent=10, spaceAfter=1, textColor=colors.HexColor("#1b3d6e"))
CAP = ParagraphStyle("cap", parent=BODY, fontSize=7.8, leading=10, alignment=TA_CENTER,
                     textColor=colors.HexColor("#4a4a4a"))

WORDS = []  # prose paragraphs, for the word count (notation is excluded)


def P(text: str, style=BODY):
    """Prose paragraph (counted towards the word limit)."""
    WORDS.append(text)
    return Paragraph(text, style)


def M(lines: str):
    """Notation block (not counted towards the word limit)."""
    out = []
    for line in lines.strip("\n").splitlines():
        line = line.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        out.append(Paragraph(line.replace(" ", "&nbsp;"), MATH))
    out.append(Spacer(1, 4))
    return out


# --------------------------------------------------------------------------
# Figure 1: logic of the analysis
# --------------------------------------------------------------------------
def logic_figure(path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 2.5))
    ax.set_xlim(0, 100); ax.set_ylim(0, 34); ax.axis("off")
    blue, orange, grey = "#257de0", "#f47230", "#6b6b6b"
    boxes = [
        (1, "run_pipeline.sh  (Bash)", "parse options · fetch from\nNCBI · validate · cache ·\nSHA-256 · versions", blue),
        (35, "genome_analysis.py  (×n)", "parse GenBank · GC, GC1–3 ·\nskew, Cum · ori, ter · δ\nexit 0 / 3 / 4", orange),
        (69, "plot_results.py", "merge n genomes · neutrality\nfits · GC3, GC12 ~ GC ·\nsummary.tsv + figures", orange),
    ]
    for x, title, body, col in boxes:
        ax.add_patch(FancyBboxPatch((x, 9), 30, 19, boxstyle="round,pad=0.4,rounding_size=1.5",
                                    fc="white", ec=col, lw=1.6))
        ax.text(x + 15, 24.6, title, ha="center", va="center", fontsize=8.2, weight="bold", color="#1f1f1f")
        ax.text(x + 15, 15.8, body, ha="center", va="center", fontsize=7, color=grey, linespacing=1.4)
    for x in (31.6, 65.6):
        ax.annotate("", xy=(x + 3, 18.5), xytext=(x, 18.5),
                    arrowprops=dict(arrowstyle="-|>", color="#1f1f1f", lw=1.2))
    ax.text(33.2, 21, ".gb", fontsize=6.5, ha="center", color=grey)
    ax.text(67.2, 21, ".tsv\n.json", fontsize=6.5, ha="center", color=grey)
    ax.text(1, 3.5, "accessions.txt  →", fontsize=7, color=grey)
    ax.text(99, 3.5, "→  results/  (tables, figures, checksums, environment)", fontsize=7,
            color=grey, ha="right")
    ax.text(50, 31.5, "any non-zero exit code stops the pipeline and names the failing genome",
            fontsize=6.8, ha="center", color=grey, style="italic")
    fig.tight_layout(pad=0.2)
    fig.savefig(path, dpi=300)
    plt.close(fig)


# --------------------------------------------------------------------------
# Numbers for the Results section
# --------------------------------------------------------------------------
def red(text: str) -> str:
    return f'<font color="#c0392b"><b>[{text}]</b></font>'


def load_numbers(results: Path | None) -> dict:
    if results is None:
        keys = ["n", "gc_min", "gc_max", "s3", "r2_3", "p3", "s12", "r2_12", "nslope_min",
                "nslope_max", "beta_note", "d_med", "d_max", "k_eps", "h1", "h2", "worst"]
        return {k: red(k) for k in keys}
    table = pd.read_csv(results / "summary.tsv", sep="\t")
    stats_txt = (results / "cross_genome_stats.txt").read_text()

    def reg(col):
        m = re.search(rf"{col}\s+~ genome_gc: slope = (\S+), r = \S+, R\^2 = (\S+), p = (\S+)", stats_txt)
        if not m:
            raise SystemExit(f"cannot find {col} regression in cross_genome_stats.txt")
        return float(m.group(1)), float(m.group(2)), float(m.group(3))

    s3, r2_3, p3 = reg("mean_gc3")
    s12, r2_12, _ = reg("mean_gc12")
    d = table["ori_to_dnaA_frac"].dropna()
    worst = table.loc[table["ori_to_dnaA_frac"].idxmax()]
    k = int((d < EPS).sum())
    return {
        "n": str(len(table)),
        "gc_min": f"{table['genome_gc'].min() * 100:.1f}",
        "gc_max": f"{table['genome_gc'].max() * 100:.1f}",
        "s3": f"{s3:.2f}", "r2_3": f"{r2_3:.2f}", "p3": f"{p3:.1e}",
        "s12": f"{s12:.2f}", "r2_12": f"{r2_12:.2f}",
        "nslope_min": f"{table['neutrality_slope'].min():.2f}",
        "nslope_max": f"{table['neutrality_slope'].max():.2f}",
        "d_med": f"{d.median() * 100:.2f}", "d_max": f"{d.max() * 100:.2f}",
        "k_eps": f"{k} of {len(d)}",
        "h1": "supported" if s3 > s12 else "not supported",
        "h2": "holds for every genome" if k == len(d) else "does not hold for every genome",
        "worst": f"<i>{worst['species']}</i>",
        "beta_note": ("; because every value is well below 1, GC12 is constrained by selection "
                      "rather than set by mutation pressure alone"
                      if table["neutrality_slope"].max() < 0.5 else ""),
    }


# --------------------------------------------------------------------------
# Report content
# --------------------------------------------------------------------------
def build(results: Path | None, out: Path, author: str, student_id: str) -> int:
    tmp = out.parent / "_logic.png"
    logic_figure(tmp)
    v = load_numbers(results)
    skew_png = results / "fig1_cumulative_skew.png" if results else None

    s = []
    s.append(Paragraph("Reproducible prediction of replication origins and codon-position "
                       "GC bias in bacterial chromosomes", H1))
    s.append(Paragraph(f"{author} · {student_id} · Core Computer Science coursework", SUB))

    # 1 ---------------------------------------------------------------
    s.append(Paragraph("1  Task specification", H2))
    s.append(P(
        "The system takes a list of annotated bacterial chromosomes and answers two questions. "
        "<b>Q1:</b> how does GC content at each codon position scale with genome-wide GC content? "
        "<b>Q2:</b> does the minimum of the cumulative GC skew locate the replication origin, "
        "using the start of the annotated <i>dnaA</i> gene as the reference point? "
        "The objects and functions are defined as follows."))
    s += M("""
A = (a1, …, an)                                   accession list, n ≥ 3
fetch(a) = g = (S, F),  S ∈ {A,C,G,T,N}^L circular,  F = set of CDS intervals
GC(x)    = (#G(x) + #C(x)) / (#A(x) + #C(x) + #G(x) + #T(x))
F'       = { c ∈ F : |c| ≥ 300, |c| ≡ 0 (mod 3), c not pseudo }
c ∈ F'   = u1 u2 … um (codons, stop codon removed)
GCk(c)   = GC(u1[k] u2[k] … um[k]),  k ∈ {1,2,3};   GC12 = (GC1 + GC2) / 2
Wj       = S[j·w, min((j+1)·w, L)),   j = 0 … ⌈L/w⌉ − 1
sj       = (#G(Wj) − #C(Wj)) / (#G(Wj) + #C(Wj));     Cumj = Σ(i ≤ j) si
ori      = mid(W argmin Cum);   ter = mid(W argmax Cum)
d(x, y)  = min(|x − y|, L − |x − y|);                δ = d(ori, dnaA) / L
""")
    s.append(P(
        "Per genome the output is the tuple (GC, mean GC1–3, neutrality slope β, ori, ter, δ), "
        "where β is the least-squares slope of GC12 on GC3 over F′. Across genomes the system "
        "fits the regressions below and tests two hypotheses."))
    s += M(f"""
mean GC3 = a3 + b3·GC        mean GC12 = a12 + b12·GC
H1:  b3 > b12                H2:  δ < ε = {EPS} for every genome
pre:  sequence present ∧ ambiguous ≤ 0.01·L ∧ L ≥ 2w ∧ F' ≠ ∅
post: 0 ≤ GCk ≤ 1 ∧ (d(ori, ter)/L ≥ 0.25, else warning)
""")

    # 2 ---------------------------------------------------------------
    s.append(Paragraph("2  System design", H2))
    s.append(KeepTogether([Image(str(tmp), width=17 * cm, height=17 * cm * 2.5 / 7.2),
                           Paragraph("Figure 1. Logic of the analysis: three stages that "
                                     "communicate only through files.", CAP)]))
    s.append(Spacer(1, 4))
    s.append(P(
        "The pipeline is a composition of three programs. Bash handles orchestration and data "
        "acquisition; Python handles computation. Because the stages share only files, any stage "
        "can be rerun or inspected on its own."))

    # 3 ---------------------------------------------------------------
    s.append(Paragraph("3  Programming approaches", H2))
    bullets = [
        "<b>Two languages.</b> <font name='Mono'>run_pipeline.sh</font> downloads each genome "
        "from NCBI E-utilities with <font name='Mono'>curl</font>, caches it and runs the Python stages. "
        "Python does the parsing, numerical work and statistics.",
        "<b>Structure.</b> A <font name='Mono'>GenomeAnalyser</font> class holds one genome. Its "
        "constructor validates the record, and each analysis step is a method. Results are returned "
        "as a <font name='Mono'>GenomeSummary</font> dataclass. The definitions in §1 are pure "
        "functions (<font name='Mono'>gc_fraction</font>, <font name='Mono'>windowed_gc_skew</font>, "
        "<font name='Mono'>circular_distance</font>), so each can be tested in isolation. "
        "<font name='Mono'>ResultSet</font> loads and merges the per-genome outputs. In Bash, each step is a function.",
        "<b>Libraries.</b> Biopython parses GenBank, and <font name='Mono'>feature.extract</font> "
        "correctly handles reverse strands and joined locations, which would be error-prone to "
        "rewrite. NumPy <font name='Mono'>add.reduceat</font> counts bases per window without "
        "Python loops. pandas holds the tables. SciPy <font name='Mono'>linregress</font> "
        "gives the slope, r and p together. matplotlib uses the Agg backend, so figures render "
        "the same on any machine.",
        "<b>Command-line arguments.</b> Bash <font name='Mono'>getopts</font> (-e, -a, -o, -w, -f, -h) "
        "and Python <font name='Mono'>argparse</font> with a custom "
        "<font name='Mono'>positive_int</font> type reject bad input before any work starts.",
        "<b>Validity of outputs.</b> Errors are raised as an exception hierarchy "
        "(<font name='Mono'>AnalysisError</font> → <font name='Mono'>InputFileError</font>, exit 3; "
        "<font name='Mono'>ValidationError</font>, exit 4) that checks the preconditions in §1. "
        "Bash runs with <font name='Mono'>set -euo pipefail</font>, accepts a download only if it reads "
        "LOCUS…ORIGIN…//, writes it atomically (<font name='Mono'>.part</font> then "
        "<font name='Mono'>mv</font>) and passes on each child's exit code.",
        "<b>Reproducibility and testing.</b> Library versions are pinned, and SHA-256 checksums and "
        "software versions are recorded for every run. Sixteen pytest tests include a "
        "synthetic chromosome whose origin, terminus and GC3 are known in advance.",
    ]
    for b in bullets:
        s.append(P("•&nbsp;&nbsp;" + b, ParagraphStyle("b", parent=BODY, leftIndent=10,
                                                         firstLineIndent=-8)))
    s.append(P("The code file follows this grammar. <font name='Mono'>unpack_submission.py</font> "
               "reverses it, and each recovered file was byte-identical to its source."))
    s += M("""
codefile:    (fileheader filecontent)+
fileheader:  '----- 8< --- ' filename ' --------' NEWLINE
""")

    # 4 ---------------------------------------------------------------
    s.append(Paragraph("4  Results", H2))
    s.append(P(
        f"The analysis covered n = {v['n']} genomes, with GC content from {v['gc_min']}% to {v['gc_max']}%. "
        f"Mean GC3 rose with genome GC (b3 = {v['s3']}, R² = {v['r2_3']}, p = {v['p3']}), "
        f"while GC12 changed more slowly (b12 = {v['s12']}, R² = {v['r2_12']}), so H1 is {v['h1']}. "
        f"Within each genome the neutrality slope β ranged from {v['nslope_min']} to "
        f"{v['nslope_max']}{v['beta_note']}. For Q2, the predicted origin lay a median "
        f"{v['d_med']}% of genome length from <i>dnaA</i> (maximum {v['d_max']}%, in {v['worst']}), "
        f"within ε for {v['k_eps']} genomes, so H2 {v['h2']} (Figure 2)."))
    if skew_png and skew_png.is_file():
        from PIL import Image as PILImage
        wpx, hpx = PILImage.open(skew_png).size
        s.append(KeepTogether([Image(str(skew_png), width=17 * cm, height=17 * cm * hpx / wpx),
                               Paragraph("Figure 2. Cumulative GC skew per genome. The dashed line "
                                         "marks the predicted origin; the orange line marks <i>dnaA</i>.",
                                         CAP)]))
    else:
        s.append(Paragraph(red("Figure 2: results/fig1_cumulative_skew.png is inserted here "
                               "when run with -r results"), CAP))
    s.append(P(
        "<b>Limitations.</b> Skew-based prediction assumes a circular chromosome whose two "
        "halves are copied symmetrically, and its resolution is ±w/2. <i>dnaA</i> is only a proxy "
        "for the true origin, and genomes with a noisy skew curve give a less precise prediction. "
        "With only n genomes, the cross-genome regression has limited statistical power."))

    doc = SimpleDocTemplate(str(out), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm,
                            topMargin=1.7 * cm, bottomMargin=1.7 * cm,
                            title="CCS coursework report", author=author)
    doc.build(s)
    tmp.unlink(missing_ok=True)

    plain = re.sub(r"<[^>]+>", " ", " ".join(WORDS)).replace("&nbsp;", " ")
    n_words = len(re.findall(r"[A-Za-z0-9][\w’'\-./%²]*", plain))
    print(f"wrote {out}  (prose words, excluding notation and captions: {n_words})")
    return 0 if n_words <= 700 else 4


def main() -> int:
    p = argparse.ArgumentParser(description="Build the coursework report PDF.")
    p.add_argument("-r", "--results", type=Path, help="results directory (omit for a draft)")
    p.add_argument("-o", "--out", type=Path, default=Path("report.pdf"))
    p.add_argument("--author", default="Mythili Pavazhavannan")
    p.add_argument("--student-id", default="24081194")
    a = p.parse_args()
    if a.results and not (a.results / "summary.tsv").is_file():
        print(f"error: {a.results}/summary.tsv not found - run run_pipeline.sh first",
              file=sys.stderr)
        return 3
    return build(a.results, a.out, a.author, a.student_id)


if __name__ == "__main__":
    sys.exit(main())
