#!/usr/bin/env python3
"""
make_test_genome.py - write a synthetic GenBank chromosome with known
properties, used to test the pipeline without a network connection.

The genome is built so the correct answers are known in advance:
  * the first half is G-rich and the second half C-rich, so the cumulative
    GC skew is lowest at position 0 (the origin) and highest at the
    midpoint (the terminus);
  * a gene called dnaA starts at position 200, next to the origin;
  * every CDS has GC3 set by --gc3, so GC3 can be checked.

Usage: make_test_genome.py OUT.gb [--length 400000] [--gc3 0.7] [--seed 1]
"""

import argparse
import random
import sys

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO


def biased_block(n: int, g: float, c: float, rng: random.Random) -> str:
    at = (1 - g - c) / 2
    return "".join(rng.choices("GCAT", weights=[g, c, at, at], k=n))


def make_cds(n_codons: int, gc3: float, rng: random.Random) -> str:
    codons = ["ATG"]
    for _ in range(n_codons - 2):
        first2 = "".join(rng.choices("ACGT", k=2))
        third = rng.choice("GC") if rng.random() < gc3 else rng.choice("AT")
        codon = first2 + third
        while codon in {"TAA", "TAG", "TGA"}:
            codon = "".join(rng.choices("ACGT", k=2)) + third
        codons.append(codon)
    codons.append("TAA")
    return "".join(codons)


def build(length: int, gc3: float, seed: int) -> SeqRecord:
    rng = random.Random(seed)
    half = length // 2
    seq = list(biased_block(half, 0.30, 0.20, rng) + biased_block(length - half, 0.20, 0.30, rng))
    features = []
    # Ten 900-bp genes spread around the chromosome; the first is dnaA.
    for i, start in enumerate(range(200, length - 1000, length // 10)):
        cds = make_cds(300, gc3, rng)
        seq[start:start + len(cds)] = cds
        quals = {"locus_tag": [f"TEST_{i:04d}"]}
        if i == 0:
            quals["gene"] = ["dnaA"]
        features.append(SeqFeature(FeatureLocation(start, start + len(cds), strand=1),
                                   type="CDS", qualifiers=quals))
    rec = SeqRecord(Seq("".join(seq)), id="TEST_000001.1", name="TEST_000001",
                    description="Synthetic test chromosome", features=features)
    rec.annotations.update({"molecule_type": "DNA", "topology": "circular",
                            "organism": "Testus syntheticus"})
    return rec


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    p.add_argument("out")
    p.add_argument("--length", type=int, default=400_000)
    p.add_argument("--gc3", type=float, default=0.7)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--id", default="TEST_000001.1")
    p.add_argument("--organism", default="Testus syntheticus")
    a = p.parse_args()
    rec = build(a.length, a.gc3, a.seed)
    rec.id, rec.name = a.id, a.id.split(".")[0]
    rec.annotations["organism"] = a.organism
    SeqIO.write(rec, a.out, "genbank")
    return 0


if __name__ == "__main__":
    sys.exit(main())
