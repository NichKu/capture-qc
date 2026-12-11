# UMI grouping, duplex consensus calling, re-alignment and filtering.
# Runs only at the depths listed in `consensus_depths`.

CONS = config["consensus"]


rule group_reads_by_umi:
    input:
        f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.aligned.bam",
    output:
        bam=temp(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.grouped.bam"),
        hist=f"{OUT}/{{sample}}/{{depth}}x/metrics/{{sample}}.umi_family_sizes.txt",
    params:
        jmem=java_mem("group", 0.6),
        sortmem=sort_mem("group"),
        strategy=config["umi"].get("group_strategy", "Paired"),
        edits=config["umi"].get("group_edits", 1),
        mapq=config["umi"].get("group_min_map_q", 1),
    threads: res("group", "threads")
    resources:
        mem_mb=res("group", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/group.log",
    shell:
        """
        (samtools sort -@ {threads} -m {params.sortmem} --template-coordinate -T {output.bam}.tmp {input} \
          | fgbio {params.jmem} --compression 1 --async-io GroupReadsByUmi \
              --input /dev/stdin --output {output.bam} --strategy {params.strategy} \
              --edits {params.edits} --min-map-q {params.mapq} --family-size-histogram {output.hist}
        ) 2> {log}
        """


rule duplex_seq_metrics:
    input:
        bam=f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.grouped.bam",
        baits=lambda wc: f"{OUT}/panels/{panel_of(wc)}/baits.interval_list",
        targets=lambda wc: f"{OUT}/panels/{panel_of(wc)}/targets.interval_list",
    output:
        fam=f"{OUT}/{{sample}}/{{depth}}x/metrics/{{sample}}.duplex_family_sizes.txt",
        yld=f"{OUT}/{{sample}}/{{depth}}x/metrics/{{sample}}.duplex_yield_metrics.txt",
    params:
        jmem=java_mem("group"),
        prefix=f"{OUT}/{{sample}}/{{depth}}x/metrics/{{sample}}",
        intervals=lambda wc, input: {"baits": f"--intervals {input.baits}", "targets": f"--intervals {input.targets}"}.get(
            str(CONS.get("duplex_metrics_intervals", "baits")).lower(), ""),
    resources:
        mem_mb=res("group", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/duplex_metrics.log",
    shell:
        """
        fgbio {params.jmem} CollectDuplexSeqMetrics --input {input.bam} \
            --output {params.prefix} {params.intervals} 2> {log}
        """


rule call_duplex_consensus:
    input:
        f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.grouped.bam",
    output:
        temp(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.consensus.unmapped.bam"),
    params:
        jmem=java_mem("consensus"),
        min_reads=CONS.get("min_reads", "1"),
        pre=CONS.get("error_rate_pre_umi", 45),
        post=CONS.get("error_rate_post_umi", 30),
        minq=CONS.get("min_input_base_quality", 20),
    threads: res("consensus", "threads")
    resources:
        mem_mb=res("consensus", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/call_consensus.log",
    shell:
        """
        fgbio {params.jmem} --compression 1 CallDuplexConsensusReads \
            --input {input} --output {output} --read-name-prefix {wildcards.sample} \
            --error-rate-pre-umi {params.pre} --error-rate-post-umi {params.post} \
            --min-input-base-quality {params.minq} --min-reads {params.min_reads} \
            --threads {threads} 2> {log}
        """


rule align_filter_consensus:
    input:
        ubam=f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.consensus.unmapped.bam",
        ref=GENOME,
        idx=INDEX_FILES,
        fai=GENOME + ".fai",
        dict=DICT,
    output:
        bam=keep(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.consensus.bam"),
        bai=keep(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.consensus.bam.bai"),
    params:
        aligner=ALIGNER,
        jmem="-Xmx3g",
        sortmem=sort_mem("align"),
        min_reads=CONS.get("filter_min_reads", "1"),
        minq=CONS.get("filter_min_base_quality", 30),
        max_read_err=CONS.get("filter_max_read_error_rate", 0.025),
        max_base_err=CONS.get("filter_max_base_error_rate", 0.1),
        max_nocall=CONS.get("filter_max_no_call_fraction", 0.2),
        filter_cmd=lambda wc, input: (
            f"fgbio -Xmx3g --compression 0 FilterConsensusReads --input /dev/stdin --output /dev/stdout "
            f"--ref {input.ref} --min-reads {CONS.get('filter_min_reads', '1')} "
            f"--min-base-quality {CONS.get('filter_min_base_quality', 30)} "
            f"--max-read-error-rate {CONS.get('filter_max_read_error_rate', 0.025)} "
            f"--max-base-error-rate {CONS.get('filter_max_base_error_rate', 0.1)} "
            f"--max-no-calls {CONS.get('filter_max_no_call_fraction', 0.2)}"
            if CONS.get("filter", False) else "cat"
        ),
    threads: res("align", "threads")
    resources:
        mem_mb=res("align", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/align_filter_consensus.log",
    shell:
        """
        (samtools fastq {input.ubam} \
          | {params.aligner} mem -t {threads} -p -K 150000000 -Y {input.ref} - \
          | fgbio {params.jmem} --compression 0 ZipperBams --unmapped {input.ubam} --ref {input.ref} \
              --tags-to-reverse Consensus --tags-to-revcomp Consensus \
          | {params.filter_cmd} \
          | samtools sort -@ {threads} -m {params.sortmem} -T {output.bam}.tmp --write-index -o {output.bam}##idx##{output.bai} -
        ) 2> {log}
        """
