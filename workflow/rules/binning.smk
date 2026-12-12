# Binning contigs into MAGs, then assessing and classifying them.
#
# Bin quality is reported against MIMAG (Bowers et al. 2017, Nat Biotechnol 35:725),
# the standard the field actually uses when it says "high-quality MAG". Encoding the
# tiers here means a bin's label means the same thing in every run.


rule map_reads_to_contigs:
    """Coverage per contig, which is what MetaBAT2 bins on alongside composition."""
    input:
        contigs="results/assembly/{sample}/{sample}.contigs.fasta",
        reads=reads_for_assembly,
    output:
        bam="results/binning/{sample}/{sample}.sorted.bam",
        bai="results/binning/{sample}/{sample}.sorted.bam.bai",
    threads: 8
    log:
        "logs/binning/{sample}.map.log",
    conda:
        "../envs/binning.yaml"
    shell:
        """
        (minimap2 -ax map-ont -t {threads} {input.contigs} {input.reads} \
           | samtools sort -@ {threads} -o {output.bam} -
         samtools index {output.bam}) 2> {log}
        """


rule contig_depth:
    input:
        bam="results/binning/{sample}/{sample}.sorted.bam",
    output:
        "results/binning/{sample}/depth.txt",
    log:
        "logs/binning/{sample}.depth.log",
    conda:
        "../envs/binning.yaml"
    shell:
        "jgi_summarize_bam_contig_depths --outputDepth {output} {input.bam} > {log} 2>&1"


rule metabat2:
    input:
        contigs="results/assembly/{sample}/{sample}.contigs.fasta",
        depth="results/binning/{sample}/depth.txt",
    output:
        directory("results/binning/{sample}/bins"),
    params:
        prefix="results/binning/{sample}/bins/bin",
        minlen=PARAMS.get("metabat_min_contig", 2500),
    threads: 8
    log:
        "logs/binning/{sample}.metabat2.log",
    conda:
        "../envs/binning.yaml"
    shell:
        """
        mkdir -p {output}
        metabat2 -i {input.contigs} -a {input.depth} -o {params.prefix} \
          -m {params.minlen} -t {threads} --unbinned > {log} 2>&1
        """


rule checkm2_bins:
    input:
        bins=expand("results/binning/{sample}/bins", sample=ALL_SAMPLES),
        db=lambda w: DB["checkm2"],
    output:
        report="results/binning/checkm2/quality_report.tsv",
    params:
        outdir=lambda w, output: str(Path(output.report).parent),
        indirs=lambda w, input: " ".join(input.bins),
    threads: 16
    log:
        "logs/binning/checkm2.log",
    conda:
        "../envs/binning.yaml"
    shell:
        """
        checkm2 predict --input {params.indirs} --output-directory {params.outdir} \
          --extension fa --threads {threads} --database_path {input.db} --force \
          > {log} 2>&1
        """


rule gtdbtk:
    input:
        bins=expand("results/binning/{sample}/bins", sample=ALL_SAMPLES),
        db=lambda w: DB["gtdbtk"],
    output:
        summary="results/binning/gtdbtk/gtdbtk.bac120.summary.tsv",
    params:
        outdir=lambda w, output: str(Path(output.summary).parent),
        batchfile="results/binning/gtdbtk_batchfile.tsv",
    threads: 16
    log:
        "logs/binning/gtdbtk.log",
    conda:
        "../envs/gtdbtk.yaml"
    shell:
        """
        : > {params.batchfile}
        for d in {input.bins}; do
          sample=$(basename $(dirname $d))
          for f in $d/*.fa; do
            [ -e "$f" ] || continue
            printf "%s\t%s__%s\n" "$(realpath $f)" "$sample" "$(basename $f .fa)" \
              >> {params.batchfile}
          done
        done
        GTDBTK_DATA_PATH={input.db} gtdbtk classify_wf \
          --batchfile {params.batchfile} --out_dir {params.outdir} \
          --cpus {threads} --skip_ani_screen > {log} 2>&1
        """


rule summarise_mags:
    """Join CheckM2 and GTDB-Tk, and assign each bin a MIMAG tier."""
    input:
        checkm2="results/binning/checkm2/quality_report.tsv",
        gtdbtk="results/binning/gtdbtk/gtdbtk.bac120.summary.tsv",
    output:
        quality="results/summary/mag_quality.tsv",
        taxonomy="results/summary/mag_taxonomy.tsv",
    params:
        samples=ALL_SAMPLES,
    log:
        "logs/summary/mags.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/summarise_mags.py"
