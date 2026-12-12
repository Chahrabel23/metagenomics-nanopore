"""Single-page HTML run report."""

import csv
import html
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

params = snakemake.params
inputs = snakemake.input

TIER_LABEL = {
    "high_quality_cc": "High quality (completeness and contamination only)",
    "medium_quality": "Medium quality",
    "low_quality": "Low quality",
    "failed_contamination": "Failed: contamination 10% or more",
}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def table(rows, columns=None, limit=None):
    if not rows:
        return "<p class='note'>No rows.</p>"
    columns = columns or list(rows[0].keys())
    shown = rows[:limit] if limit else rows
    head = "".join(f"<th>{html.escape(c)}</th>" for c in columns)
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(r.get(c, '')))}</td>" for c in columns) + "</tr>"
        for r in shown
    )
    more = (
        f"<p class='note'>Showing {len(shown)} of {len(rows)} rows. "
        "The full table is the TSV next to this file.</p>"
        if limit and len(rows) > limit
        else ""
    )
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>{more}"


sections = []

groups = Counter(m["group"] for m in params.samples.values())
sections.append(
    "<h2>Samples</h2>"
    + table([{"group": g, "samples": n} for g, n in sorted(groups.items())])
)

if hasattr(inputs, "reads"):
    sections.append("<h2>Reads</h2>" + table(read_tsv(inputs.reads)))

if hasattr(inputs, "profile"):
    rows = read_tsv(inputs.profile)
    unclassified = next((r for r in rows if r.get("taxon") == "unclassified_percent"), None)
    taxa = [r for r in rows if r.get("taxon") != "unclassified_percent"]
    note = ""
    if unclassified:
        pairs = ", ".join(f"{k} = {v}%" for k, v in unclassified.items() if k != "taxon")
        note = (
            f"<p class='note'>Unclassified reads: {html.escape(pairs)}. "
            "A high unclassified fraction usually means the database does not cover "
            "what is in the sample, not that the sample is empty.</p>"
        )
    sections.append(
        "<h2>Taxonomic profile</h2>"
        + f"<p class='note'>{len(taxa)} taxa above the abundance cut-off. "
        "Values are relative abundance within the classified fraction.</p>"
        + note
        + table(taxa, limit=40)
    )

if hasattr(inputs, "mags"):
    rows = read_tsv(inputs.mags)
    tiers = Counter(r["mimag_tier"] for r in rows)
    sections.append(
        "<h2>MAG quality</h2>"
        + "<p class='note'>Tiers follow MIMAG (Bowers et al. 2017). "
        "The high-quality tier here is based on completeness and contamination only: "
        "the rRNA and tRNA criteria need an annotation this workflow does not run, so "
        "a bin that meets the numeric thresholds is labelled "
        "<code>high_quality_cc</code> rather than high quality outright.</p>"
        + table(
            [{"tier": TIER_LABEL.get(t, t), "bins": n} for t, n in sorted(tiers.items())]
        )
        + table(rows, limit=40)
    )

if hasattr(inputs, "taxonomy"):
    rows = [r for r in read_tsv(inputs.taxonomy) if r.get("mimag_tier") != "failed_contamination"]
    sections.append(
        "<h2>MAG taxonomy</h2>"
        + "<p class='note'>GTDB-Tk classifications. Bins that failed contamination are "
        "left out of this table, because a classification for a mixed bin is not "
        "meaningful.</p>"
        + table(
            rows,
            ["sample", "bin", "mimag_tier", "phylum", "family", "genus", "species"],
            limit=40,
        )
    )

if hasattr(inputs, "amr"):
    rows = read_tsv(inputs.amr)
    trusted = [r for r in rows if r["mimag_tier"] in ("high_quality_cc", "medium_quality")]
    sections.append(
        "<h2>Resistance genes in MAGs</h2>"
        + f"<p class='note'>{len(rows)} hits, {len(trusted)} of them in high- or "
        "medium-quality MAGs. The tier travels with each hit on purpose: a gene in a "
        "bin that failed contamination may belong to a different organism.</p>"
        + table(
            rows,
            ["sample", "bin", "mimag_tier", "genus", "gene", "class", "identity"],
            limit=60,
        )
    )

versions = read_tsv(inputs.versions)

doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{html.escape(str(params.run_id))} &middot; Nanopore metagenomics report</title>
<style>
 body {{ font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
        color:#1b1f24; max-width:1100px; margin:2.5rem auto; padding:0 1.5rem; }}
 h1 {{ font-size:1.5rem; margin:0 0 .2rem; }}
 h2 {{ font-size:.78rem; text-transform:uppercase; letter-spacing:.09em; color:#6b7280;
       border-bottom:1px solid #e5e7eb; padding-bottom:.4rem; margin:2.4rem 0 .9rem; }}
 .sub {{ color:#6b7280; margin:0 0 2rem; }}
 table {{ border-collapse:collapse; width:100%; font-size:13px; margin:.3rem 0 1rem; }}
 th,td {{ text-align:left; padding:.4rem .7rem; border-bottom:1px solid #e5e7eb; }}
 th {{ font-size:.7rem; text-transform:uppercase; letter-spacing:.06em; color:#6b7280; }}
 td:nth-child(n+2) {{ font-variant-numeric:tabular-nums; }}
 .note {{ color:#6b7280; font-size:12.5px; }}
 code {{ background:#f6f7f9; padding:.08rem .3rem; font-size:12px; }}
 footer {{ margin-top:3rem; padding-top:1rem; border-top:1px solid #e5e7eb;
           color:#6b7280; font-size:12px; }}
</style></head><body>
<h1>Nanopore metagenomics report</h1>
<p class="sub">{html.escape(str(params.run_id))} &middot;
 {len(params.samples)} samples &middot; stages: {html.escape(", ".join(params.stages))}
 &middot; {datetime.now(timezone.utc).isoformat(timespec="seconds")}</p>
{"".join(sections)}
<h2>Software versions</h2>
{table(versions)}
<footer>metagenomics-nanopore {html.escape(str(params.pipeline_version))}.
 Every table on this page is also written as a TSV under <code>results/summary/</code>.</footer>
</body></html>
"""

Path(snakemake.output.html).write_text(doc, encoding="utf-8")
with open(snakemake.log[0], "w") as log:
    log.write(f"report written with {len(sections)} sections\n")
