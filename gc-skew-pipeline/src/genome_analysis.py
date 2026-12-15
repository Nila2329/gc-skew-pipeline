#!/usr/bin/env python3
"""
genome_analysis.py - nucleotide composition and replication-origin analysis
of one annotated bacterial chromosome (GenBank format).

For a single genome this script:
  1. validates and parses the GenBank file (Biopython SeqIO);
  2. computes whole-genome GC content;
  3. computes GC content at codon positions 1, 2 and 3 for every
     protein-coding gene (CDS) that passes quality filters;
  4. computes windowed and cumulative GC skew, (G - C) / (G + C), and
     predicts the replication origin (minimum of the cumulative skew)
     and terminus (maximum);
  5. compares the predicted origin with the annotated dnaA gene, which
     sits next to oriC in most bacteria;
  6. writes three output files to the output directory:
        <acc>.summary.json   one-record summary of the genome
        <acc>.genes.tsv      per-gene GC1/GC2/GC3
        <acc>.skew.tsv       windowed and cumulative GC skew

Exit codes (so the calling shell script can detect failures):
  0  success
  2  bad command-line arguments (raised by argparse)
  3  input file missing, unreadable or not valid GenBank
  4  biological validation failed (e.g. no usable CDS, sequence too short)
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from dataclasses import dataclass, asdict, field
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import UndefinedSequenceError
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord

EXIT_OK = 0
EXIT_INPUT_ERROR = 3
EXIT_VALIDATION_ERROR = 4

STOP_CODONS = {"TAA", "TAG", "TGA"}

log = logging.getLogger("genome_analysis")


# --------------------------------------------------------------------------
# Exceptions
# --------------------------------------------------------------------------
class AnalysisError(Exception):
    """Base class for errors that should stop the analysis."""

    exit_code = EXIT_VALIDATION_ERROR


class InputFileError(AnalysisError):
    """The input file is missing, unreadable or not valid GenBank."""

    exit_code = EXIT_INPUT_ERROR


class ValidationError(AnalysisError):
    """The data were read but fail a biological sanity check."""

    exit_code = EXIT_VALIDATION_ERROR


# --------------------------------------------------------------------------
# Small, pure functions (easy to unit test)
# --------------------------------------------------------------------------
def gc_fraction(seq: str) -> float:
    """GC fraction of `seq`, counting only unambiguous bases A, C, G, T.

    Ambiguous bases (N, R, Y, ...) are ignored rather than counted as
    non-GC, so assembly gaps do not bias the result.
    """
    seq = seq.upper()
    g, c = seq.count("G"), seq.count("C")
    acgt = g + c + seq.count("A") + seq.count("T")
    if acgt == 0:
        raise ValidationError("sequence contains no unambiguous bases")
    return (g + c) / acgt


def codon_position_gc(cds: str) -> tuple[float, float, float]:
    """GC fraction at codon positions 1, 2 and 3 of a coding sequence.

    The final codon is dropped if it is a stop codon, because stop codons
    are under different constraints from sense codons.
    """
    cds = cds.upper()
    if len(cds) % 3 != 0:
        raise ValidationError("coding sequence length is not a multiple of 3")
    if cds[-3:] in STOP_CODONS:
        cds = cds[:-3]
    return tuple(gc_fraction(cds[i::3]) for i in range(3))  # type: ignore


def windowed_gc_skew(seq: str, window: int) -> pd.DataFrame:
    """GC skew (G - C) / (G + C) in non-overlapping windows.

    Returns a table with window start, midpoint, skew and cumulative skew.
    A window with no G or C gets skew 0. The last, shorter window is kept
    so the whole chromosome is covered.
    """
    if window <= 0:
        raise ValueError("window must be a positive integer")
    seq = seq.upper()
    if len(seq) < 2 * window:
        raise ValidationError(
            f"sequence ({len(seq)} bp) is shorter than two windows ({window} bp)"
        )
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    is_g = (arr == ord("G")).astype(np.int64)
    is_c = (arr == ord("C")).astype(np.int64)
    starts = np.arange(0, len(arr), window)
    g = np.add.reduceat(is_g, starts)
    c = np.add.reduceat(is_c, starts)
    total = g + c
    skew = np.divide(g - c, total, out=np.zeros(len(starts)), where=total > 0)
    ends = np.minimum(starts + window, len(arr))
    return pd.DataFrame(
        {
            "start": starts,
            "midpoint": (starts + ends) // 2,
            "gc_skew": skew,
            "cumulative_skew": np.cumsum(skew),
        }
    )


def circular_distance(a: int, b: int, length: int) -> int:
    """Shortest distance between positions a and b on a circle of `length`."""
    d = abs(a - b) % length
    return min(d, length - d)


# --------------------------------------------------------------------------
# Result container
# --------------------------------------------------------------------------
@dataclass
class GenomeSummary:
    accession: str
    organism: str
    length_bp: int
    genome_gc: float
    n_cds_total: int
    n_cds_used: int
    mean_gc1: float
    mean_gc2: float
    mean_gc3: float
    window_bp: int
    predicted_ori: int
    predicted_ter: int
    ori_ter_separation_frac: float
    dnaA_start: int | None = None
    ori_to_dnaA_bp: int | None = None
    ori_to_dnaA_frac: float | None = None
    warnings: list[str] = field(default_factory=list)


# --------------------------------------------------------------------------
# Main analysis class
# --------------------------------------------------------------------------
class GenomeAnalyser:
    """Run every analysis step on one GenBank chromosome record."""

    def __init__(self, record: SeqRecord, window: int = 10_000, min_cds_len: int = 300):
        self.record = record
        try:
            self.seq = str(record.seq).upper()
        except UndefinedSequenceError as exc:
            raise InputFileError(
                "record has no sequence (download with rettype=gbwithparts)"
            ) from exc
        self.window = window
        self.min_cds_len = min_cds_len
        self.warnings: list[str] = []
        self._validate_record()

    # ---- construction from a file ------------------------------------
    @classmethod
    def from_genbank(cls, path: Path, **kwargs) -> "GenomeAnalyser":
        """Read the first record of a GenBank file, with clear errors."""
        if not path.is_file():
            raise InputFileError(f"input file not found: {path}")
        try:
            records = list(SeqIO.parse(str(path), "genbank"))
        except (ValueError, OSError) as exc:  # Biopython raises ValueError on bad format
            raise InputFileError(f"could not parse {path} as GenBank: {exc}") from exc
        if not records:
            raise InputFileError(f"{path} contains no GenBank records")
        if len(records) > 1:
            log.warning("%s has %d records; analysing only the first", path, len(records))
        return cls(records[0], **kwargs)

    # ---- validation ---------------------------------------------------
    def _validate_record(self) -> None:
        if len(self.seq) == 0:
            raise InputFileError("record has an empty sequence")
        n_ambiguous = len(self.seq) - sum(self.seq.count(b) for b in "ACGT")
        if n_ambiguous / len(self.seq) > 0.01:
            raise ValidationError(
                f"{n_ambiguous} ambiguous bases (>1% of the sequence); assembly too incomplete"
            )
        if n_ambiguous:
            self.warnings.append(f"{n_ambiguous} ambiguous bases ignored")
        topology = self.record.annotations.get("topology", "unknown")
        if topology != "circular":
            self.warnings.append(
                f"topology is '{topology}'; origin prediction assumes a circular chromosome"
            )

    # ---- coding sequences --------------------------------------------
    def _usable_cds(self) -> list[SeqFeature]:
        cds = [f for f in self.record.features if f.type == "CDS"]
        self.n_cds_total = len(cds)
        return [f for f in cds if "pseudo" not in f.qualifiers and "pseudogene" not in f.qualifiers]

    def gene_table(self) -> pd.DataFrame:
        """Per-gene GC at codon positions 1-3 for CDS passing the filters."""
        rows = []
        skipped = 0
        for feat in self._usable_cds():
            nt = str(feat.extract(self.record.seq)).upper()
            if len(nt) < self.min_cds_len or len(nt) % 3 != 0:
                skipped += 1
                continue
            try:
                gc1, gc2, gc3 = codon_position_gc(nt)
            except ValidationError:
                skipped += 1
                continue
            rows.append(
                {
                    "locus_tag": feat.qualifiers.get("locus_tag", ["NA"])[0],
                    "gene": feat.qualifiers.get("gene", ["NA"])[0],
                    "start": int(feat.location.start),
                    "end": int(feat.location.end),
                    "strand": int(feat.location.strand or 0),
                    "length": len(nt),
                    "gc1": gc1,
                    "gc2": gc2,
                    "gc3": gc3,
                    "gc12": (gc1 + gc2) / 2,
                }
            )
        if not rows:
            raise ValidationError("no protein-coding genes passed the quality filters")
        if skipped:
            self.warnings.append(f"{skipped} CDS skipped (short, partial or frame errors)")
        return pd.DataFrame(rows)

    def dnaA_start(self) -> int | None:
        """Start coordinate (5' end) of the annotated dnaA gene, if any."""
        for feat in self.record.features:
            if feat.type == "CDS" and "dnaA" in feat.qualifiers.get("gene", []):
                strand = feat.location.strand or 1
                return int(feat.location.start if strand >= 0 else feat.location.end)
        self.warnings.append("no CDS annotated as dnaA; origin check not possible")
        return None

    # ---- full analysis -------------------------------------------------
    def run(self) -> tuple[GenomeSummary, pd.DataFrame, pd.DataFrame]:
        L = len(self.seq)
        genes = self.gene_table()
        skew = windowed_gc_skew(self.seq, self.window)
        ori = int(skew.loc[skew["cumulative_skew"].idxmin(), "midpoint"])
        ter = int(skew.loc[skew["cumulative_skew"].idxmax(), "midpoint"])
        sep = circular_distance(ori, ter, L) / L
        if sep < 0.25:
            self.warnings.append(
                f"predicted ori and ter are only {sep:.2f} of the genome apart; "
                "skew signal is weak"
            )
        dnaa = self.dnaA_start()
        summary = GenomeSummary(
            accession=self.record.id,
            organism=self.record.annotations.get("organism", "unknown"),
            length_bp=L,
            genome_gc=gc_fraction(self.seq),
            n_cds_total=self.n_cds_total,
            n_cds_used=len(genes),
            mean_gc1=float(genes["gc1"].mean()),
            mean_gc2=float(genes["gc2"].mean()),
            mean_gc3=float(genes["gc3"].mean()),
            window_bp=self.window,
            predicted_ori=ori,
            predicted_ter=ter,
            ori_ter_separation_frac=sep,
        )
        if dnaa is not None:
            d = circular_distance(ori, dnaa, L)
            summary.dnaA_start = dnaa
            summary.ori_to_dnaA_bp = d
            summary.ori_to_dnaA_frac = d / L
        summary.warnings = self.warnings
        return summary, genes, skew


# --------------------------------------------------------------------------
# Command-line interface
# --------------------------------------------------------------------------
def positive_int(text: str) -> int:
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError(f"must be a positive integer, got {text}")
    return value


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="GC composition and GC-skew origin analysis of one GenBank chromosome."
    )
    p.add_argument("genbank", type=Path, help="input GenBank file (.gb/.gbk)")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="directory for results")
    p.add_argument("-w", "--window", type=positive_int, default=10_000,
                   help="GC-skew window size in bp (default 10000)")
    p.add_argument("-m", "--min-cds-len", type=positive_int, default=300,
                   help="minimum CDS length in bp to include (default 300)")
    p.add_argument("-v", "--verbose", action="store_true", help="print debug messages")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="[genome_analysis] %(levelname)s: %(message)s",
    )
    try:
        analyser = GenomeAnalyser.from_genbank(
            args.genbank, window=args.window, min_cds_len=args.min_cds_len
        )
        summary, genes, skew = analyser.run()
    except AnalysisError as exc:
        log.error("%s", exc)
        return exc.exit_code

    args.outdir.mkdir(parents=True, exist_ok=True)
    stem = args.outdir / summary.accession
    with open(f"{stem}.summary.json", "w") as fh:
        json.dump(asdict(summary), fh, indent=2)
    genes.to_csv(f"{stem}.genes.tsv", sep="\t", index=False, float_format="%.5f")
    skew.to_csv(f"{stem}.skew.tsv", sep="\t", index=False, float_format="%.6f")

    for w in summary.warnings:
        log.warning("%s: %s", summary.accession, w)
    log.info(
        "%s (%s): GC=%.3f, GC3=%.3f, %d CDS, ori=%d, dnaA offset=%s bp",
        summary.accession, summary.organism, summary.genome_gc, summary.mean_gc3,
        summary.n_cds_used, summary.predicted_ori, summary.ori_to_dnaA_bp,
    )
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
