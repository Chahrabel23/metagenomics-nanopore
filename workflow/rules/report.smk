# Run report and traceability.


rule report:
    input:
        unpack(report_inputs),
    output:
        html="results/summary/report.html",
    params:
        run_id=config.get("run_id", "run"),
        samples=SAMPLES,
        stages=REQUESTED,
        pipeline_version=PIPELINE_VERSION,
    log:
        "logs/summary/report.log",
    conda:
        "../envs/python.yaml"
    script:
        "../scripts/report.py"


rule software_versions:
    input:
        expand(
            "results/pipeline_info/versions/{env}.tsv",
            env=["reads", "profile", "assembly", "binning", "amr"],
        ),
    output:
        "results/pipeline_info/software_versions.tsv",
    log:
        "logs/pipeline_info/versions.log",
    conda:
        "../envs/base.yaml"
    shell:
        """
        (printf "tool\tversion\n"; cat {input} | sort -u) > {output} 2> {log}
        """
