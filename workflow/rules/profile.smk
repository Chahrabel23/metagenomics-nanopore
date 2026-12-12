# Read-based taxonomic profiling.
#
# Kraken2 assigns reads to taxa, Bracken re-estimates abundance at a chosen rank.
# The distinction matters: Kraken2's own read counts are not abundances, because
# reads that cannot be resolved below genus stay at higher ranks and the counts at
# species level are biased low. Bracken redistributes them.


rule kraken2:
    input:
        reads=reads_for_assembly,
        db=lambda w: DB["kraken2"],
    output:
        report="results/profile/kraken2/{sample}.report.txt",
        out=temp("results/profile/kraken2/{sample}.kraken2"),
    threads: 8
    log:
        "logs/kraken2/{sample}.log",
    conda:
        "../envs/profile.yaml"
    shell:
        """
        kraken2 --db {input.db} --threads {threads} \
          --report {output.report} --output {output.out} \
          {input.reads} > {log} 2>&1
        """


rule bracken:
    input:
        report="results/profile/kraken2/{sample}.report.txt",
        db=lambda w: DB["kraken2"],
    output:
        report="results/profile/bracken/{sample}.bracken.tsv",
    params:
        rank=PARAMS.get("bracken_rank", "S"),
        # Nanopore reads are long and variable, so the read length Bracken was built
        # with matters less than for short reads, but it still has to be a length the
        # database has a distribution file for.
        read_length=PARAMS.get("bracken_read_length", 1000),
        threshold=PARAMS.get("bracken_threshold", 10),
    log:
        "logs/bracken/{sample}.log",
    conda:
        "../envs/profile.yaml"
    shell:
        """
        bracken -d {input.db} -i {input.report} -o {output.report} \
          -r {params.read_length} -l {params.rank} -t {params.threshold} > {log} 2>&1
        """


rule krona:
    input:
        expand("results/profile/kraken2/{sample}.report.txt", sample=ALL_SAMPLES),
    output:
        "results/profile/krona.html",
    log:
        "logs/krona/krona.log",
    conda:
        "../envs/profile.yaml"
    shell:
        "ktImportTaxonomy -t 5 -m 3 -o {output} {input} > {log} 2>&1"


rule merge_profiles:
    """One abundance table across samples, plus the fraction each sample lost to
    unclassified reads, which is the number that says whether the database fitted
    the sample at all."""
    input:
        bracken=expand("results/profile/bracken/{sample}.bracken.tsv", sample=ALL_SAMPLES),
        kraken=expand("results/profile/kraken2/{sample}.report.txt", sample=ALL_SAMPLES),
        krona="results/profile/krona.html",
    output:
        tsv="results/summary/taxonomic_profile.tsv",
        relative="results/summary/taxonomic_profile_relative.tsv",
    params:
        samples=ALL_SAMPLES,
        min_fraction=PARAMS.get("min_relative_abundance", 0.001),
    log:
        "logs/summary/profile.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/merge_profiles.py"
