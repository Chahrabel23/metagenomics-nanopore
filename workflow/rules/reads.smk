# Read preparation: adapter removal, length and quality filtering, optional host
# depletion, and read statistics.


rule porechop:
    input:
        lambda w: SAMPLES[w.sample]["fastq"],
    output:
        temp("results/reads/{sample}.chopped.fastq.gz"),
    threads: 4
    log:
        "logs/porechop/{sample}.log",
    conda:
        "../envs/reads.yaml"
    shell:
        "porechop --input {input} --output {output} --threads {threads} > {log} 2>&1"


rule filtlong:
    """Length and quality filtering.

    No --target_bases here, unlike an isolate assembly. Subsampling a metagenome to a
    fixed depth throws away the rare members, which are usually the reason the sample
    was sequenced.
    """
    input:
        "results/reads/{sample}.chopped.fastq.gz",
    output:
        "results/reads/{sample}.filtered.fastq.gz",
    params:
        extra=PARAMS.get("filtlong", "--min_length 1000 --min_mean_q 10"),
    log:
        "logs/filtlong/{sample}.log",
    conda:
        "../envs/reads.yaml"
    shell:
        "filtlong {params.extra} {input} 2> {log} | gzip > {output}"


rule host_removal:
    """Map to the host genome and keep what does not align.

    For stool, tissue or insect samples the host fraction can be most of the run.
    Leaving it in slows assembly, produces host contigs that bin as a spurious MAG,
    and in human samples means carrying host sequence further than necessary.
    """
    input:
        reads="results/reads/{sample}.filtered.fastq.gz",
        host=lambda w: DB["host_genome"],
    output:
        reads="results/reads/{sample}.dehosted.fastq.gz",
        stats="results/qc/host_removal/{sample}.txt",
    threads: 8
    log:
        "logs/host_removal/{sample}.log",
    conda:
        "../envs/reads.yaml"
    shell:
        """
        (minimap2 -ax map-ont -t {threads} {input.host} {input.reads} \
           | samtools view -bS - > results/reads/{wildcards.sample}.host.bam
         samtools flagstat results/reads/{wildcards.sample}.host.bam > {output.stats}
         samtools fastq -n -f 4 results/reads/{wildcards.sample}.host.bam \
           | gzip > {output.reads}
         rm -f results/reads/{wildcards.sample}.host.bam) 2> {log}
        """


rule nanoplot:
    input:
        reads_for_assembly,
    output:
        stats="results/qc/nanoplot/{sample}/{sample}_NanoStats.txt",
    params:
        outdir="results/qc/nanoplot/{sample}",
    threads: 2
    log:
        "logs/nanoplot/{sample}.log",
    conda:
        "../envs/reads.yaml"
    shell:
        """
        NanoPlot --fastq {input} --outdir {params.outdir} --threads {threads} \
          --prefix {wildcards.sample}_ --tsv_stats > {log} 2>&1
        """


rule read_stats:
    input:
        nanoplot=expand(
            "results/qc/nanoplot/{sample}/{sample}_NanoStats.txt", sample=ALL_SAMPLES
        ),
    output:
        "results/summary/read_stats.tsv",
    params:
        samples=ALL_SAMPLES,
        host_removed=bool(DB.get("host_genome")),
    log:
        "logs/summary/read_stats.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/summarise_reads.py"
