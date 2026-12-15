#!/usr/bin/env python3
"""
plot_results.py - combine per-genome results from genome_analysis.py,
run the cross-genome statistics and draw the figures.

Inputs  (in --results):  *.summary.json, *.genes.tsv, *.skew.tsv
Outputs (in --outdir):
    summary.tsv               one row per genome, plus neutrality statistics
    cross_genome_stats.txt    regression of mean GC3 / GC12 on genome GC
    fig1_cumulative_skew.png  cumulative GC skew with predicted ori and dnaA
    fig2_neutrality.png       GC12 vs GC3 per gene, one panel per genome
    fig3_gc3_vs_genome_gc.png mean GC3 and GC12 against genome GC

Exit codes: 0 success, 2 bad arguments, 3 missing/invalid inputs,
            4 too few genomes for the cross-genome regression.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # no display needed; identical output on any machine
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

EXIT_OK, EXIT_INPUT_ERROR, EXIT_VALIDATION_ERROR = 0, 3, 4

# Colours: one accent hue for the data of interest, greys for context.
BLUE, ORANGE = "#257de0", "#f47230"
GREY, INK, INK_2 = "#b8b8b8", "#1f1f1f", "#6b6b6b"

log = logging.getLogger("plot_results")


class ResultsError(Exception):
    exit_code = EXIT_INPUT_ERROR


class TooFewGenomesError(ResultsError):
    exit_code = EXIT_VALIDATION_ERROR


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------
class ResultSet:
    """All per-genome outputs found in one results directory."""

    def __init__(self, results_dir: Path):
        if not results_dir.is_dir():
            raise ResultsError(f"results directory not found: {results_dir}")
        self.dir = results_dir
        files = sorted(results_dir.glob("*.summary.json"))
        if not files:
            raise ResultsError(f"no *.summary.json files in {results_dir}")
        self.summaries = []
        for f in files:
            try:
                self.summaries.append(json.loads(f.read_text()))
            except json.JSONDecodeError as exc:
                raise ResultsError(f"corrupt summary file {f}: {exc}") from exc
        # Sort low -> high GC so every figure reads in the same order.
        self.summaries.sort(key=lambda s: s["genome_gc"])
        self.genes = {s["accession"]: self._read_tsv(s["accession"], "genes") for s in self.summaries}
        self.skew = {s["accession"]: self._read_tsv(s["accession"], "skew") for s in self.summaries}

    def _read_tsv(self, acc: str, kind: str) -> pd.DataFrame:
        path = self.dir / f"{acc}.{kind}.tsv"
        if not path.is_file():
            raise ResultsError(f"missing {path} (did genome_analysis.py finish?)")
        df = pd.read_csv(path, sep="\t")
        if df.empty:
            raise ResultsError(f"{path} is empty")
        return df


def short_name(organism: str) -> str:
    """'Escherichia coli str. K-12 substr. MG1655' -> 'E. coli'."""
    parts = organism.split()
    return f"{parts[0][0]}. {parts[1]}" if len(parts) >= 2 else organism


# --------------------------------------------------------------------------
# Statistics
# --------------------------------------------------------------------------
def neutrality_stats(genes: pd.DataFrame) -> dict:
    """Neutrality plot regression of GC12 on GC3 (Sueoka 1988).

    A slope near 0 means GC3 varies without GC12 following it (selection
    dominates); a slope near 1 means mutation pressure shapes all codon
    positions equally.
    """
    res = stats.linregress(genes["gc3"], genes["gc12"])
    return {"neutrality_slope": res.slope, "neutrality_intercept": res.intercept,
            "neutrality_r": res.rvalue, "neutrality_p": res.pvalue}


def build_summary_table(rs: ResultSet) -> pd.DataFrame:
    rows = []
    for s in rs.summaries:
        row = {k: v for k, v in s.items() if k != "warnings"}
        row["species"] = short_name(s["organism"])
        row.update(neutrality_stats(rs.genes[s["accession"]]))
        rows.append(row)
    return pd.DataFrame(rows)


def cross_genome_stats(table: pd.DataFrame) -> str:
    if len(table) < 3:
        raise TooFewGenomesError(
            f"need at least 3 genomes for the cross-genome regression, got {len(table)}"
        )
    lines = [f"Cross-genome regressions (n = {len(table)} genomes)", ""]
    for col in ("mean_gc3", "mean_gc12"):
        r = stats.linregress(table["genome_gc"], table[col])
        lines.append(
            f"{col:<10} ~ genome_gc: slope = {r.slope:.3f}, r = {r.rvalue:.3f}, "
            f"R^2 = {r.rvalue**2:.3f}, p = {r.pvalue:.2e}"
        )
    lines.append("")
    lines.append(
        "Median ori-to-dnaA distance: "
        f"{table['ori_to_dnaA_frac'].median() * 100:.2f}% of genome length"
    )
    return "\n".join(lines) + "\n"


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def _style(ax: plt.Axes) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GREY)
    ax.tick_params(colors=INK_2, labelsize=8)
    ax.grid(color="#ececec", linewidth=0.6)
    ax.set_axisbelow(True)


def _panel_grid(n: int) -> tuple[plt.Figure, np.ndarray]:
    ncol = 3 if n > 4 else n
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.8 * nrow), squeeze=False)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    return fig, axes


def plot_skew(rs: ResultSet, out: Path) -> None:
    fig, axes = _panel_grid(len(rs.summaries))
    for ax, s in zip(axes.flat, rs.summaries):
        sk = rs.skew[s["accession"]]
        mb = sk["midpoint"] / 1e6
        ax.plot(mb, sk["cumulative_skew"], color=BLUE, linewidth=2)
        ax.axvline(s["predicted_ori"] / 1e6, color=INK, linewidth=1, linestyle="--")
        if s.get("dnaA_start") is not None:
            ax.axvline(s["dnaA_start"] / 1e6, color=ORANGE, linewidth=1.5)
        ax.set_title(f"{short_name(s['organism'])}  ({s['genome_gc']*100:.1f}% GC)",
                     fontsize=9, color=INK, style="italic", loc="left")
        ax.set_xlabel("Position (Mb)", fontsize=8, color=INK_2)
        ax.set_ylabel("Cumulative GC skew", fontsize=8, color=INK_2)
        _style(ax)
    handles = [plt.Line2D([], [], color=BLUE, lw=2, label="Cumulative GC skew"),
               plt.Line2D([], [], color=INK, lw=1, ls="--", label="Predicted origin (minimum)"),
               plt.Line2D([], [], color=ORANGE, lw=1.5, label="Annotated dnaA")]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def plot_neutrality(rs: ResultSet, table: pd.DataFrame, out: Path) -> None:
    fig, axes = _panel_grid(len(rs.summaries))
    for ax, s in zip(axes.flat, rs.summaries):
        g = rs.genes[s["accession"]]
        row = table.set_index("accession").loc[s["accession"]]
        ax.scatter(g["gc3"], g["gc12"], s=3, color=GREY, alpha=0.5, linewidths=0, rasterized=True)
        xs = np.array([g["gc3"].min(), g["gc3"].max()])  # fit drawn only over the data
        ax.plot(xs, row["neutrality_intercept"] + row["neutrality_slope"] * xs, color=BLUE, lw=2)
        ax.plot([0, 1], [0, 1], color=INK_2, lw=0.8, ls=":")
        ax.set_xlim(0, 1); ax.set_ylim(0.2, 0.8)
        ax.set_title(short_name(s["organism"]), fontsize=9, color=INK, style="italic", loc="left")
        ax.text(0.03, 0.92, f"slope = {row['neutrality_slope']:.2f}\nr = {row['neutrality_r']:.2f}",
                transform=ax.transAxes, fontsize=8, color=INK, va="top")
        ax.set_xlabel("GC3", fontsize=8, color=INK_2)
        ax.set_ylabel("GC12", fontsize=8, color=INK_2)
        _style(ax)
    handles = [plt.Line2D([], [], marker="o", ls="", color=GREY, label="One gene"),
               plt.Line2D([], [], color=BLUE, lw=2, label="Least-squares fit"),
               plt.Line2D([], [], color=INK_2, lw=0.8, ls=":", label="y = x (pure mutation bias)")]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def plot_gc3_vs_genome(table: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    gc12 = (table["mean_gc1"] + table["mean_gc2"]) / 2
    x = table["genome_gc"]
    for y, colour, label in ((table["mean_gc3"], BLUE, "GC3"), (gc12, ORANGE, "GC12")):
        r = stats.linregress(x, y)
        xs = np.linspace(x.min(), x.max(), 2)
        ax.plot(xs, r.intercept + r.slope * xs, color=colour, lw=2, alpha=0.6)
        ax.scatter(x, y, s=50, color=colour, edgecolors="white", linewidths=2, zorder=3,
                   label=f"{label} (slope {r.slope:.2f})")
    for xi, yi, name in zip(x, table["mean_gc3"], table["species"]):
        ax.annotate(name, (xi, yi), xytext=(6, -3), textcoords="offset points",
                    fontsize=7, color=INK_2, style="italic")
    ax.set_xlabel("Genome GC content", fontsize=9, color=INK_2)
    ax.set_ylabel("Mean GC at codon position", fontsize=9, color=INK_2)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Summarise and plot genome_analysis.py results.")
    p.add_argument("-r", "--results", type=Path, required=True,
                   help="directory containing per-genome results")
    p.add_argument("-o", "--outdir", type=Path, required=True,
                   help="directory for the summary table and figures")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="[plot_results] %(levelname)s: %(message)s")
    try:
        rs = ResultSet(args.results)
        table = build_summary_table(rs)
        table["mean_gc12"] = (table["mean_gc1"] + table["mean_gc2"]) / 2
        stats_text = cross_genome_stats(table)
    except ResultsError as exc:
        log.error("%s", exc)
        return exc.exit_code

    args.outdir.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.outdir / "summary.tsv", sep="\t", index=False, float_format="%.5f")
    (args.outdir / "cross_genome_stats.txt").write_text(stats_text)
    plot_skew(rs, args.outdir / "fig1_cumulative_skew.png")
    plot_neutrality(rs, table, args.outdir / "fig2_neutrality.png")
    plot_gc3_vs_genome(table, args.outdir / "fig3_gc3_vs_genome_gc.png")
    print(stats_text, end="")
    log.info("wrote summary table and 3 figures to %s", args.outdir)
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
