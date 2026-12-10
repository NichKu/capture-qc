# Picard CollectHsMetrics, shared by the raw (markdup) and consensus branches.


rule hsmetrics:
    input:
        bam=f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.{{kind}}.bam",
        ref=GENOME,
        fai=GENOME + ".fai",
        dict=f"{REFDIR}/genome.dict",
        baits=lambda wc: f"{OUT}/panels/{panel_of(wc)}/baits.interval_list",
        targets=lambda wc: f"{OUT}/panels/{panel_of(wc)}/targets.interval_list",
    output:
        f"{OUT}/{{sample}}/{{depth}}x/metrics/{{sample}}.{{kind}}.hs_metrics.txt",
    wildcard_constraints:
        kind="markdup|consensus",
    params:
        jmem=java_mem("hsmetrics"),
        bait_name=lambda wc: Path(PANELS[panel_of(wc)]["probes"]).name.removesuffix(".gz").removesuffix(".bed"),
        cap=config["hsmetrics"].get("coverage_cap", 100000),
        mq=config["hsmetrics"].get("min_mapping_quality", 20),
        bq=config["hsmetrics"].get("min_base_quality", 20),
    threads: res("hsmetrics", "threads")
    resources:
        mem_mb=res("hsmetrics", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/hsmetrics_{{kind}}.log",
    shell:
        """
        picard {params.jmem} CollectHsMetrics I={input.bam} O={output} R={input.ref} \
            BAIT_INTERVALS={input.baits} TARGET_INTERVALS={input.targets} \
            BAIT_SET_NAME={params.bait_name} COVERAGE_CAP={params.cap} \
            MINIMUM_MAPPING_QUALITY={params.mq} MINIMUM_BASE_QUALITY={params.bq} \
            VALIDATION_STRINGENCY=SILENT 2> {log}
        """
