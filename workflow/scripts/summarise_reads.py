"""Read counts and length statistics per sample, from the NanoPlot stats files."""

import csv
from pathlib import Path

samples = list(snakemake.params.samples)
host_removed = bool(snakemake.params.host_removed)

WANTED = {
    "number_of_reads": "reads",
    "number_of_bases": "bases",
    "median_read_length": "median_length",
    "mean_read_length": "mean_length",
    "read_length_stdev": "length_stdev",
    "n50": "read_n50",
    "mean_qual": "mean_quality",
    "median_qual": "median_quality",
}

rows = []
for sample, path in zip(samples, snakemake.input.nanoplot):
    values = {}
    for line in Path(path).read_text().splitlines():
        parts = [p.strip() for p in line.split("\t")]
        if len(parts) >= 2:
            key = parts[0].lower().replace(" ", "_").replace(":", "")
            if key in WANTED:
                values[WANTED[key]] = parts[1]
    row = {"sample": sample, "host_depleted": "yes" if host_removed else "no"}
    row.update({v: values.get(v, "") for v in WANTED.values()})
    rows.append(row)

with open(snakemake.output[0], "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

with open(snakemake.log[0], "w") as log:
    log.write(f"{len(rows)} samples summarised\n")
