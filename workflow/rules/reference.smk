# Reference preparation: link FASTA, build .fai, .dict and aligner index once.


rule link_reference:
    input:
        config["reference"]["fasta"],
    output:
        GENOME,
    log:
        f"{REFDIR}/logs/link_reference.log",
    shell:
        """
        mkdir -p $(dirname {output})
        case "{input}" in
          *.gz) (pigz -dc {input} > {output}) 2> {log} ;;
          *)    ln -sf $(readlink -f {input}) {output} 2> {log} ;;
        esac
        """


rule faidx:
    input:
        GENOME,
    output:
        GENOME + ".fai",
    log:
        f"{REFDIR}/logs/faidx.log",
    shell:
        "samtools faidx {input} 2> {log}"


rule sequence_dictionary:
    input:
        GENOME,
    output:
        f"{REFDIR}/genome.dict",
    params:
        jmem=java_mem("default"),
    resources:
        mem_mb=res("default", "mem_mb"),
    log:
        f"{REFDIR}/logs/dict.log",
    shell:
        "picard {params.jmem} CreateSequenceDictionary R={input} O={output} 2> {log}"


rule aligner_index:
    input:
        GENOME,
    output:
        INDEX_FILES,
    threads: res("index", "threads")
    resources:
        mem_mb=res("index", "mem_mb"),
    params:
        aligner=ALIGNER,
    log:
        f"{REFDIR}/logs/{ALIGNER}_index.log",
    shell:
        "{params.aligner} index {input} > {log} 2>&1"


# Panel intervals: BED -> Picard interval_list, plus the merged bait territory
rule interval_lists:
    input:
        probes=lambda wc: PANELS[wc.panel]["probes"],
        targets=lambda wc: PANELS[wc.panel]["targets"],
        dict=f"{REFDIR}/genome.dict",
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
