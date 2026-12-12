"""Join CheckM2 and GTDB-Tk, and label each bin against the MIMAG standard.

MIMAG (Bowers et al. 2017, Nature Biotechnology 35:725-731) is what the field means
by "high-quality MAG", and the tiers are specific:

  high quality    > 90% complete, < 5% contamination, plus 23S, 16S and 5S rRNA and
                  at least 18 tRNAs
  medium quality  >= 50% complete, < 10% contamination
  low quality     < 50% complete, < 10% contamination

The rRNA and tRNA part of the high-quality definition needs an annotation this
workflow does not run, so a bin that meets the completeness and contamination
thresholds is labelled `high_quality_cc` rather than `high_quality`: it meets the
numeric criteria and the RNA criteria have not been checked. Calling it high quality
outright would overstate what was measured.
"""

import csv
from pathlib import Path


def num(value, default=0.0):
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def mimag_tier(completeness, contamination):
    if contamination >= 10:
        return "failed_contamination"
    if completeness > 90 and contamination < 5:
        return "high_quality_cc"
    if completeness >= 50:
        return "medium_quality"
    return "low_quality"


# CheckM2 keys on the bin file name; GTDB-Tk on the label from the batchfile,
# which is "{sample}__{bin}".
checkm = {}
with open(snakemake.input.checkm2, newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        name = (row.get("Name") or row.get("name") or "").strip()
        if name:
            checkm[name] = row

taxonomy = {}
gtdb_path = Path(snakemake.input.gtdbtk)
if gtdb_path.exists():
    with gtdb_path.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            label = (row.get("user_genome") or "").strip()
            if label:
                taxonomy[label] = row

rows = []
for name, c in sorted(checkm.items()):
    # CheckM2 was given several bin directories at once, so the bin name alone does
    # not say which sample it came from. GTDB-Tk labels carry it; fall back to
    # matching on the bin name suffix.
    label = next((k for k in taxonomy if k.endswith(f"__{name}")), name)
    sample = label.split("__")[0] if "__" in label else ""
    t = taxonomy.get(label, {})

    completeness = num(c.get("Completeness"))
    contamination = num(c.get("Contamination"))
    classification = (t.get("classification") or "").strip()
    ranks = dict(
        part.split("__", 1) for part in classification.split(";") if "__" in part
    ) if classification else {}

    rows.append(
        {
            "sample": sample,
            "bin": name,
            "completeness": round(completeness, 2),
            "contamination": round(contamination, 2),
            "mimag_tier": mimag_tier(completeness, contamination),
            "genome_size": c.get("Genome_Size", ""),
            "gc_content": c.get("GC_Content", ""),
            "n_contigs": c.get("Total_Contigs", ""),
            "coding_density": c.get("Coding_Density", ""),
            "domain": ranks.get("d", ""),
            "phylum": ranks.get("p", ""),
            "class": ranks.get("c", ""),
            "order": ranks.get("o", ""),
            "family": ranks.get("f", ""),
            "genus": ranks.get("g", ""),
            "species": ranks.get("s", ""),
            "classification": classification,
            "closest_reference": t.get("fastani_reference", "")
            or t.get("closest_genome_reference", ""),
        }
    )

quality_cols = [
    "sample", "bin", "completeness", "contamination", "mimag_tier",
    "genome_size", "gc_content", "n_contigs", "coding_density",
]
taxonomy_cols = [
    "sample", "bin", "mimag_tier", "domain", "phylum", "class", "order",
    "family", "genus", "species", "closest_reference", "classification",
]

for path, cols in ((snakemake.output.quality, quality_cols),
                   (snakemake.output.taxonomy, taxonomy_cols)):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

tiers = {}
for r in rows:
    tiers[r["mimag_tier"]] = tiers.get(r["mimag_tier"], 0) + 1

with open(snakemake.log[0], "w") as log:
    log.write(f"{len(rows)} bins assessed\n")
    for tier, n in sorted(tiers.items()):
        log.write(f"  {tier}: {n}\n")
    unclassified = sum(1 for r in rows if not r["classification"])
    if unclassified:
        log.write(f"  {unclassified} bins without a GTDB-Tk classification\n")
