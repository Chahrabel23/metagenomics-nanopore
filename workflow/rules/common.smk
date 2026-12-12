import csv
import os
from pathlib import Path


def _abs(path):
    return str(Path(path).expanduser().resolve()) if path else ""


def read_samples(path):
    """Read and validate the sample sheet.

    Columns: sample, fastq, group
      fastq   one Nanopore FASTQ per sample, gzipped or not
      group   free-text label used to group samples in the report (timepoint,
              treatment, host); optional, defaults to "all"
    """
    with open(path) as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t") if r.get("sample")]
    if not rows:
        raise ValueError(f"Sample sheet {path} has no rows")

    needed = {"sample", "fastq"}
    missing = needed - set(rows[0].keys())
    if missing:
        raise ValueError(f"Sample sheet {path} is missing columns: {sorted(missing)}")

    table = {}
    for r in rows:
        name = r["sample"].strip()
        if name in table:
            raise ValueError(f"Duplicated sample name: {name}")
        if os.sep in name or name[0] == ".":
            raise ValueError(
                f"Sample name {name!r} must not contain a path separator or start with a dot"
            )
        fastq = _abs(r["fastq"].strip())
        if not fastq:
            raise ValueError(f"Sample {name}: no fastq path given")
        table[name] = {"fastq": fastq, "group": (r.get("group") or "all").strip() or "all"}
    return table


SAMPLES = read_samples(config["samples"])
ALL_SAMPLES = sorted(SAMPLES)
PARAMS = config.get("params", {})
DB = {k: _abs(v) for k, v in (config.get("databases") or {}).items()}

GROUPS = sorted({s["group"] for s in SAMPLES.values()})


wildcard_constraints:
    sample="|".join(re.escape(s) for s in ALL_SAMPLES) if ALL_SAMPLES else "^$",


# ---------------------------------------------------------------------------
# Stages
# ---------------------------------------------------------------------------
# Read-based profiling and assembly-based binning answer different questions and
# cost very different amounts. Profiling is cheap and tells you what is there.
# Binning is expensive and gives you genomes you can type and screen for AMR.
# Many runs only want the first, so the two are selectable.

STAGES = ["profile", "assembly", "binning", "amr"]
REQUESTED = [t.strip().lower() for t in config.get("targets", STAGES)]

unknown = [t for t in REQUESTED if t not in STAGES]
if unknown:
    raise ValueError(f"Unknown target(s) {unknown}. Choose from {STAGES}")

if "binning" in REQUESTED and "assembly" not in REQUESTED:
    raise ValueError("targets includes 'binning', which needs 'assembly' as well")
if "amr" in REQUESTED and "binning" not in REQUESTED:
    raise ValueError("targets includes 'amr', which screens MAGs and so needs 'binning'")
if "profile" in REQUESTED and not DB.get("kraken2"):
    raise ValueError("targets includes 'profile' but databases.kraken2 is not set")
if "binning" in REQUESTED and not DB.get("checkm2"):
    raise ValueError("targets includes 'binning' but databases.checkm2 is not set")


def reads_for_assembly(wildcards):
    """Host-depleted reads when a host genome is configured, otherwise filtered reads."""
    if DB.get("host_genome"):
        return f"results/reads/{wildcards.sample}.dehosted.fastq.gz"
    return f"results/reads/{wildcards.sample}.filtered.fastq.gz"


def wanted():
    out = ["results/summary/report.html", "results/pipeline_info/software_versions.tsv"]
    if "profile" in REQUESTED:
        out += [
            "results/summary/taxonomic_profile.tsv",
            "results/summary/read_stats.tsv",
        ]
    if "assembly" in REQUESTED:
        out += [f"results/assembly/{s}/{s}.contigs.fasta" for s in ALL_SAMPLES]
    if "binning" in REQUESTED:
        out += ["results/summary/mag_quality.tsv", "results/summary/mag_taxonomy.tsv"]
    if "amr" in REQUESTED:
        out += ["results/summary/mag_amr.tsv"]
    return out


def report_inputs(wildcards):
    wanted_files = {"versions": "results/pipeline_info/software_versions.tsv"}
    if "profile" in REQUESTED:
        wanted_files["reads"] = "results/summary/read_stats.tsv"
        wanted_files["profile"] = "results/summary/taxonomic_profile_relative.tsv"
    if "binning" in REQUESTED:
        wanted_files["mags"] = "results/summary/mag_quality.tsv"
        wanted_files["taxonomy"] = "results/summary/mag_taxonomy.tsv"
    if "amr" in REQUESTED:
        wanted_files["amr"] = "results/summary/mag_amr.tsv"
    return wanted_files
