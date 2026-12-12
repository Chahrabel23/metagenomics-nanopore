# Resistance genes in the recovered MAGs.
#
# Screening MAGs rather than raw contigs means every hit can be attributed to a
# genome with a known completeness, contamination and taxonomy. A resistance gene on
# an unbinned contig tells you the gene is in the sample; a gene in a medium-quality
# MAG classified to species tells you which organism is carrying it, which is the
# question a One Health dataset is usually assembled to answer.


rule amrfinder_bins:
    input:
        bins="results/binning/{sample}/bins",
    output:
        "results/amr/{sample}.amrfinder.tsv",
    params:
        db=lambda w: f"--database {DB['amrfinder']}" if DB.get("amrfinder") else "",
    threads: 4
    log:
        "logs/amr/{sample}.log",
    conda:
        "../envs/amr.yaml"
    shell:
        """
        : > {output}
        first=1
        for f in {input.bins}/*.fa; do
          [ -e "$f" ] || continue
          bin=$(basename "$f" .fa)
          if [ $first -eq 1 ]; then
            amrfinder --nucleotide "$f" --plus --threads {threads} {params.db} \
              --name "{wildcards.sample}__$bin" >> {output} 2>> {log}
            first=0
          else
            amrfinder --nucleotide "$f" --plus --threads {threads} {params.db} \
              --name "{wildcards.sample}__$bin" 2>> {log} | tail -n +2 >> {output}
          fi
        done
        """


rule summarise_mag_amr:
    input:
        amr=expand("results/amr/{sample}.amrfinder.tsv", sample=ALL_SAMPLES),
        quality="results/summary/mag_quality.tsv",
    output:
        "results/summary/mag_amr.tsv",
    params:
        samples=ALL_SAMPLES,
        min_identity=PARAMS.get("amr_min_identity", 90),
    log:
        "logs/summary/mag_amr.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/summarise_mag_amr.py"
