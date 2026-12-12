#!/usr/bin/env python3
"""Generate a tiny synthetic metagenome so the workflow can be exercised.

Three samples are simulated from a small community of four invented "species" at
different abundances, plus a host genome so the host-depletion branch has something
to remove. Everything is seeded.

This exists to check that the workflow runs and the DAG resolves. The genomes are far
too small and too simple for any of the biology to mean anything, and the bins it
produces are not meant to be looked at.

    python test/make_test_data.py --outdir test/data
"""

from __future__ import annotations

import argparse
import gzip
import random
from pathlib import Path

GENOME_LEN = 40_000
HOST_LEN = 50_000
LONG_MEAN = 5_000

# Four community members at deliberately uneven abundance, so a profile has a shape
# and the rare one is the kind of member that naive subsampling would lose.
COMMUNITY = {
    "species_A": 0.55,
    "species_B": 0.25,
    "species_C": 0.15,
    "species_D": 0.05,
}

# Per-sample host fraction, so host depletion has a visible effect.
SAMPLES = {
    "S01": {"group": "control", "host": 0.30, "depth": 25},
    "S02": {"group": "control", "host": 0.20, "depth": 25},
    "S03": {"group": "treated", "host": 0.45, "depth": 25},
}


def random_genome(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write_fasta(path: Path, name: str, seq: str, width: int = 70) -> None:
    with path.open("w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")


def add_errors(read: str, rng: random.Random, rate: float) -> str:
    bases = list(read)
    for j in range(len(bases)):
        if rng.random() < rate:
            bases[j] = rng.choice([b for b in "ACGT" if b != bases[j]])
    return "".join(bases)


def sample_reads(genome: str, n: int, rng: random.Random, err: float = 0.03):
    for _ in range(n):
        length = max(800, min(len(genome), int(rng.gauss(LONG_MEAN, LONG_MEAN / 3))))
        start = rng.randint(0, max(0, len(genome) - length))
        read = genome[start : start + length]
        if rng.random() < 0.5:
            read = revcomp(read)
        yield add_errors(read, rng, err)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", type=Path, default=Path("test/data"))
    ap.add_argument("--seed", type=int, default=20261212)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    args.outdir.mkdir(parents=True, exist_ok=True)

    genomes = {name: random_genome(rng, GENOME_LEN) for name in COMMUNITY}
    for name, seq in genomes.items():
        write_fasta(args.outdir / f"{name}.truth.fasta", name, seq)

    host = random_genome(rng, HOST_LEN)
    write_fasta(args.outdir / "host.fasta", "test_host", host)

    for sample, meta in SAMPLES.items():
        total = (GENOME_LEN * meta["depth"]) // LONG_MEAN * len(COMMUNITY)
        n_host = int(total * meta["host"])
        n_microbial = total - n_host

        reads = []
        for name, fraction in COMMUNITY.items():
            n = int(n_microbial * fraction)
            reads += [(f"{sample}_{name}_{i}", r)
                      for i, r in enumerate(sample_reads(genomes[name], n, rng))]
        reads += [(f"{sample}_host_{i}", r)
                  for i, r in enumerate(sample_reads(host, n_host, rng))]
        rng.shuffle(reads)

        path = args.outdir / f"{sample}.fastq.gz"
        with gzip.open(path, "wt") as fh:
            for name, seq in reads:
                fh.write(f"@{name}\n{seq}\n+\n{'5' * len(seq)}\n")
        print(f"  {sample}: {len(reads)} reads, {meta['host']:.0%} host")

    root = args.outdir.resolve()
    sheet = args.outdir / "samples_test.tsv"
    with sheet.open("w") as fh:
        fh.write("sample\tfastq\tgroup\n")
        for sample, meta in SAMPLES.items():
            fh.write(f"{sample}\t{root}/{sample}.fastq.gz\t{meta['group']}\n")

    print(f"wrote test data to {root}")
    print(f"  {len(COMMUNITY)} community members at {list(COMMUNITY.values())}")
    print(f"  sample sheet {sheet}")


if __name__ == "__main__":
    main()
