"""Resistance genes per MAG, joined to the MAG's quality tier and taxonomy.

A hit is only as trustworthy as the bin it sits in, so the tier travels with it. A
resistance gene in a bin that failed contamination may belong to a different organism
entirely, and the table says so instead of leaving the reader to find out.
"""

import csv

samples = list(snakemake.params.samples)
min_identity = float(snakemake.params.min_identity)

quality = {}
with open(snakemake.input.quality, newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        quality[f"{row['sample']}__{row['bin']}"] = row

rows = []
dropped = 0
for path in snakemake.input.amr:
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gene = (row.get("Element symbol") or row.get("Gene symbol") or "").strip()
            if not gene:
                continue
            label = (row.get("Name") or "").strip()
            try:
                identity = float(
                    row.get("% Identity to reference")
                    or row.get("% Identity to reference sequence")
                    or 0
                )
            except (TypeError, ValueError):
                identity = 0.0
            if identity < min_identity:
                dropped += 1
                continue
            q = quality.get(label, {})
            sample, _, binname = label.partition("__")
            rows.append(
                {
                    "sample": sample,
                    "bin": binname,
                    "mimag_tier": q.get("mimag_tier", "unknown"),
                    "completeness": q.get("completeness", ""),
                    "contamination": q.get("contamination", ""),
                    "gene": gene,
                    "element_type": (row.get("Element type") or "").strip(),
                    "class": (row.get("Class") or "").strip(),
                    "subclass": (row.get("Subclass") or "").strip(),
                    "identity": identity,
                    "coverage": row.get("% Coverage of reference sequence", ""),
                    "contig": row.get("Contig id", ""),
                }
            )

fields = [
    "sample", "bin", "mimag_tier", "completeness", "contamination",
    "gene", "element_type", "class", "subclass", "identity", "coverage", "contig",
]
with open(snakemake.output[0], "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(sorted(rows, key=lambda r: (r["sample"], r["bin"], r["gene"])))

with open(snakemake.log[0], "w") as log:
    log.write(f"{len(rows)} hits at >= {min_identity}% identity, {dropped} below it\n")
    trusted = sum(1 for r in rows if r["mimag_tier"] in ("high_quality_cc", "medium_quality"))
    log.write(f"{trusted} hits in high- or medium-quality MAGs\n")
