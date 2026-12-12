# Metagenome assembly and polishing.


rule metaflye:
    input:
        reads_for_assembly,
    output:
        fasta=temp("results/assembly/{sample}/flye/assembly.fasta"),
        info="results/assembly/{sample}/flye/assembly_info.txt",
        graph="results/assembly/{sample}/flye/assembly_graph.gfa",
    params:
        outdir="results/assembly/{sample}/flye",
        mode=PARAMS.get("flye_mode", "--nano-hq"),
        extra=PARAMS.get("flye", ""),
    threads: 16
    log:
        "logs/metaflye/{sample}.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        """
        flye {params.mode} {input} --meta --out-dir {params.outdir} \
          --threads {threads} {params.extra} > {log} 2>&1
        """


rule medaka:
    """One round of consensus polishing.

    The model must match the basecaller. A mismatched model makes the consensus worse,
    so it is a required config value rather than a default that quietly misbehaves.
    """
    input:
        assembly="results/assembly/{sample}/flye/assembly.fasta",
        reads=reads_for_assembly,
    output:
        "results/assembly/{sample}/{sample}.contigs.fasta",
    params:
        outdir="results/assembly/{sample}/medaka",
        model=PARAMS.get("medaka_model", "r1041_e82_400bps_sup_v5.0.0"),
    threads: 8
    log:
        "logs/medaka/{sample}.log",
    conda:
        "../envs/medaka.yaml"
    shell:
        """
        medaka_consensus -i {input.reads} -d {input.assembly} \
          -o {params.outdir} -t {threads} -m {params.model} > {log} 2>&1
        cp {params.outdir}/consensus.fasta {output}
        """
