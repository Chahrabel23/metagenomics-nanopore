# Tool versions read inside the environment that runs each tool.


rule versions_reads:
    output:
        "results/pipeline_info/versions/reads.tsv",
    log:
        "logs/versions/reads.log",
    conda:
        "../envs/reads.yaml"
    shell:
        """
        (printf "porechop\t%s\n" "$(porechop --version 2>&1)"
         printf "filtlong\t%s\n" "$(filtlong --version 2>&1 | cut -d' ' -f2)"
         printf "nanoplot\t%s\n" "$(NanoPlot --version 2>&1 | cut -d' ' -f2)"
         printf "minimap2\t%s\n" "$(minimap2 --version 2>&1)"
         printf "samtools\t%s\n" "$(samtools --version | head -1 | cut -d' ' -f2)") > {output} 2> {log}
        """


rule versions_profile:
    output:
        "results/pipeline_info/versions/profile.tsv",
    log:
        "logs/versions/profile.log",
    conda:
        "../envs/profile.yaml"
    shell:
        """
        (printf "kraken2\t%s\n" "$(kraken2 --version 2>&1 | head -1 | rev | cut -d' ' -f1 | rev)"
         printf "bracken\t%s\n" "$(bracken -v 2>&1 | rev | cut -d' ' -f1 | rev)") > {output} 2> {log}
        """


rule versions_assembly:
    output:
        "results/pipeline_info/versions/assembly.tsv",
    log:
        "logs/versions/assembly.log",
    conda:
        "../envs/assembly.yaml"
    shell:
        """
        printf "flye\t%s\n" "$(flye --version 2>&1)" > {output} 2> {log}
        """


rule versions_binning:
    output:
        "results/pipeline_info/versions/binning.tsv",
    log:
        "logs/versions/binning.log",
    conda:
        "../envs/binning.yaml"
    shell:
        """
        (printf "metabat2\t%s\n" "$(metabat2 --help 2>&1 | grep -o 'version [0-9.]*' | head -1 | cut -d' ' -f2)"
         printf "checkm2\t%s\n" "$(checkm2 --version 2>&1)") > {output} 2> {log}
        """


rule versions_amr:
    output:
        "results/pipeline_info/versions/amr.tsv",
    log:
        "logs/versions/amr.log",
    conda:
        "../envs/amr.yaml"
    shell:
        """
        printf "amrfinderplus\t%s\n" "$(amrfinder --version 2>&1)" > {output} 2> {log}
        """
