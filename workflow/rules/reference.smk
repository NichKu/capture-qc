# Reference helpers (.fai / .dict, only if missing) and panel interval lists.
# The aligner index is NOT built here; create it beforehand (see README).


rule faidx:
    input:
        GENOME,
    output:
        GENOME + ".fai",
    log:
        f"{OUT}/logs/reference/faidx.log",
    shell:
        "samtools faidx {input} 2> {log}"


rule sequence_dictionary:
    input:
        GENOME,
    output:
        DICT,
    params:
        jmem=java_mem("default"),
    resources:
        mem_mb=res("default", "mem_mb"),
    log:
        f"{OUT}/logs/reference/dict.log",
    shell:
        "picard {params.jmem} CreateSequenceDictionary R={input} O={output} 2> {log}"


# Panel intervals: BED -> Picard interval_list, plus the merged bait territory
rule interval_lists:
    input:
        probes=lambda wc: PANELS[wc.panel]["probes"],
        targets=lambda wc: PANELS[wc.panel]["targets"],
        dict=DICT,
    output:
        baits=f"{OUT}/panels/{{panel}}/baits.interval_list",
        targets=f"{OUT}/panels/{{panel}}/targets.interval_list",
        territory=f"{OUT}/panels/{{panel}}/bait_territory.txt",
    params:
        jmem=java_mem("default"),
        script=workflow.source_path("../scripts/bed_territory.py"),
    log:
        f"{OUT}/logs/panels/{{panel}}.log",
    shell:
        """
        (
        picard {params.jmem} BedToIntervalList I={input.probes} O={output.baits} SD={input.dict}
        picard {params.jmem} BedToIntervalList I={input.targets} O={output.targets} SD={input.dict}
        python {params.script} {input.probes} > {output.territory}
        ) 2> {log}
        """
