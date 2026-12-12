"""Merge per-sample Bracken tables into one abundance matrix.

Two tables come out: raw estimated read counts, and relative abundance within the
classified fraction. The unclassified fraction is reported separately rather than
folded into the denominator, because how much of a sample a database failed to
classify is itself a result, and hiding it makes a poorly matched database look fine.
"""

import csv
from collections import defaultdict
from pathlib import Path

samples = list(snakemake.params.samples)
min_fraction = float(snakemake.params.min_fraction)

counts = defaultdict(dict)   # taxon -> sample -> reads
totals = {}
unclassified = {}

for sample, path in zip(samples, snakemake.input.bracken):
    total = 0
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = (row.get("name") or "").strip()
            try:
                reads = float(row.get("new_est_reads") or 0)
            except ValueError:
                reads = 0.0
            if name:
                counts[name][sample] = reads
                total += reads
    totals[sample] = total

# The unclassified fraction only appears in the Kraken2 report, not in Bracken's.
for sample, path in zip(samples, snakemake.input.kraken):
    for line in Path(path).read_text().splitlines():
        parts = line.split("\t")
        if len(parts) >= 6 and parts[5].strip() == "unclassified":
            try:
                unclassified[sample] = float(parts[0].strip())
            except ValueError:
                unclassified[sample] = 0.0
            break
    unclassified.setdefault(sample, 0.0)

taxa = sorted(counts)

with open(snakemake.output.tsv, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["taxon"] + samples)
    for taxon in taxa:
        w.writerow([taxon] + [int(counts[taxon].get(s, 0)) for s in samples])

kept = 0
with open(snakemake.output.relative, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["taxon"] + samples)
    for taxon in taxa:
        fracs = [
            (counts[taxon].get(s, 0) / totals[s]) if totals.get(s) else 0.0 for s in samples
        ]
        if max(fracs, default=0.0) < min_fraction:
            continue
        kept += 1
        w.writerow([taxon] + [f"{f:.6f}" for f in fracs])
    w.writerow(["unclassified_percent"] + [f"{unclassified.get(s, 0.0):.3f}" for s in samples])

with open(snakemake.log[0], "w") as log:
    log.write(f"{len(taxa)} taxa across {len(samples)} samples\n")
    log.write(f"{kept} taxa above {min_fraction} relative abundance in at least one sample\n")
    for s in samples:
        log.write(f"  {s}: {int(totals.get(s, 0))} classified reads, "
                  f"{unclassified.get(s, 0.0):.2f}% unclassified\n")
