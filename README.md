# metagenomics-nanopore

Shotgun Nanopore metagenomics, from raw reads to taxonomic profiles and metagenome-assembled
genomes. Built for the stool, animal and environmental samples I work on at the Institute for
Infectious Diseases, University of Bern.

```
FASTQ ─► trimmed, host-depleted reads ─┬─► Kraken2 / Bracken ─► abundance tables
                                       │
                                       └─► metaFlye ─► MetaBAT2 ─┬─► CheckM2  ─► MIMAG tiers
                                                                 ├─► GTDB-Tk  ─► taxonomy
                                                                 └─► AMRFinderPlus
```

## Running it

```bash
python test/make_test_data.py --outdir test/data                        # synthetic community
snakemake --configfile test/config_test.yaml --use-conda --cores 8 -n   # dry run
snakemake --use-conda --cores 16                                        # real run
```

Read-based profiling and assembly-based binning answer different questions and cost very
different amounts, so `targets` decides which you get:

| Stage | What runs | Main output |
|---|---|---|
| `profile` | Porechop, Filtlong, optional host removal, NanoPlot, Kraken2, Bracken, Krona | `results/summary/taxonomic_profile.tsv` |
| `assembly` | metaFlye (`--meta`) then Medaka | `results/assembly/{sample}/{sample}.contigs.fasta` |
| `binning` | minimap2 depth, MetaBAT2, CheckM2, GTDB-Tk | `results/summary/mag_quality.tsv`, `mag_taxonomy.tsv` |
| `amr` | AMRFinderPlus on each recovered MAG | `results/summary/mag_amr.tsv` |

```bash
# just find out what is in the samples
snakemake --use-conda --cores 16 --config targets='["profile"]'
```

`binning` requires `assembly`, and `amr` requires `binning`. The workflow checks this at
startup along with the database paths, rather than failing after an hour of assembly.

## Some choices worth knowing about

**MAG quality is reported against MIMAG.** The tiers come from Bowers et al. 2017
(*Nature Biotechnology* 35:725), which is what the field means when it says "high-quality
MAG". One honest caveat is built in: MIMAG's high-quality tier also requires 23S, 16S and
5S rRNA plus at least 18 tRNAs, and this workflow does not run the annotation that would
check them. A bin meeting only the completeness and contamination thresholds is therefore
labelled `high_quality_cc`, not `high_quality`. Claiming the full tier without checking the
RNA criteria would overstate what was measured.

**Resistance genes are screened in MAGs, not raw contigs.** A hit on an unbinned contig
says the gene is somewhere in the sample. A hit in a medium-quality MAG classified to
species says which organism carries it, which is usually the actual question. Every row in
`mag_amr.tsv` carries its bin's MIMAG tier, so a hit in a bin that failed contamination is
visibly less trustworthy rather than silently equal.

**No read subsampling before assembly.** Isolate assembly benefits from capping depth;
metagenome assembly does not, because the reads you would throw away are the rare community
members that were usually the reason for sequencing.

**The unclassified fraction is reported, not hidden.** Relative abundances are computed
within the classified fraction, and the unclassified percentage is reported as its own row.
Folding it into the denominator makes a database that does not fit the sample look like it
does.

**Host depletion is optional but mapped, not trimmed.** Reads are aligned to the host genome
and the non-aligning ones kept, with the flagstat output retained so the host fraction is a
recorded number rather than an assumption.

**Tool versions are read inside the conda environment that ran each tool**, so
`results/pipeline_info/software_versions.tsv` records what actually produced the results.

## Databases

| Database | Needed for | Notes |
|---|---|---|
| Kraken2 | `profile` | Any standard build. `bracken_read_length` must match a distribution file in it |
| CheckM2 | `binning` | The DIAMOND file, e.g. `uniref100.KO.1.dmnd` |
| GTDB-Tk | `binning` | Release-locked to the GTDB-Tk version in `envs/gtdbtk.yaml` |
| AMRFinderPlus | `amr` | Optional; the conda package ships its own |
| Host genome | optional | Any FASTA; set `databases.host_genome` to enable depletion |

## How far this has been tested

**Validated by dry run, not executed end to end here.** Snakemake lints clean, the full DAG
resolves to 51 jobs across four samples' worth of stages, the stage dependencies and
database checks reject bad configurations, and `profile`-only resolves to 29 jobs. The tools
themselves need their conda environments and multi-gigabyte databases, which is a real run
on a real machine.

`test/make_test_data.py` builds a synthetic three-sample community of four invented
genomes at uneven abundance, plus a host genome at 20–45% of reads, so the host-depletion
branch and the abundance tables have something to act on. The genomes are far too small for
the biology to mean anything; the point is that the workflow runs.

## Layout

```
workflow/
  Snakefile              stage selection and final targets
  rules/                 common, reads, profile, assembly, binning, amr, report, versions
  envs/                  one conda environment per tool group
  scripts/               summary tables, MIMAG tiering, the HTML report
config/
  config.yaml            paths, databases, parameters
  samples.tsv            sample sheet template
test/
  make_test_data.py      synthetic community with a known composition
  config_test.yaml       configuration for that dataset
```

## Related repositories

- [bacterial-genomics-pipelines](https://github.com/Chahrabel23/bacterial-genomics-pipelines): bacterial WGS, assembly to core-genome phylogeny
- [microbiome-16S-analysis](https://github.com/Chahrabel23/microbiome-16S-analysis): 16S amplicon analysis in R
- [h5n1-curate](https://github.com/Chahrabel23/h5n1-curate): curation and QC of public pathogen surveillance records
- [somatic-tn](https://github.com/Chahrabel23/somatic-tn): tumour-normal somatic variant calling

## Licence

MIT
