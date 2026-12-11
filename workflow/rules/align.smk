# FASTQ -> unmapped BAM (UMIs into RX) -> aligned BAM -> MarkDuplicates


rule fastq_to_bam:
    input:
        r1=f"{OUT}/{{sample}}/{{depth}}x/fastq/{{sample}}_R1.fastq.gz",
        r2=f"{OUT}/{{sample}}/{{depth}}x/fastq/{{sample}}_R2.fastq.gz",
    output:
        temp(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.unmapped.bam"),
    params:
        jmem=java_mem("fastq_to_bam"),
        rs=config["umi"]["read_structures"],
        umi_names="--extract-umis-from-read-names true" if config["umi"].get("extract_umis_from_read_names", True) else "",
    threads: res("fastq_to_bam", "threads")
    resources:
        mem_mb=res("fastq_to_bam", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/fastq_to_bam.log",
    shell:
        """
        fgbio {params.jmem} --compression 1 --async-io FastqToBam \
            --input {input.r1} {input.r2} --read-structures {params.rs} {params.umi_names} \
            --sample {wildcards.sample} --library {wildcards.sample} \
            --read-group-id {wildcards.sample} --output {output} 2> {log}
        """


rule align:
    """Align and merge back the unmapped-BAM tags (RX etc.), coordinate-sorted."""
    input:
        ubam=f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.unmapped.bam",
        ref=GENOME,
        idx=INDEX_FILES,
        fai=GENOME + ".fai",
        dict=DICT,
    output:
        bam=temp(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.aligned.bam"),
        bai=temp(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.aligned.bam.bai"),
    params:
        aligner=ALIGNER,
        jmem="-Xmx3g",
        sortmem=sort_mem("align"),
    threads: res("align", "threads")
    resources:
        mem_mb=res("align", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/align.log",
    shell:
        """
        (samtools fastq {input.ubam} \
          | {params.aligner} mem -t {threads} -p -K 150000000 -Y {input.ref} - \
          | fgbio {params.jmem} --compression 0 ZipperBams --unmapped {input.ubam} --ref {input.ref} \
          | samtools sort -@ {threads} -m {params.sortmem} -T {output.bam}.tmp --write-index -o {output.bam}##idx##{output.bai} -
        ) 2> {log}
        """


rule markdup:
    input:
        f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.aligned.bam",
    output:
        bam=keep(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.markdup.bam"),
        bai=keep(f"{OUT}/{{sample}}/{{depth}}x/bam/{{sample}}.markdup.bai"),
        metrics=f"{OUT}/{{sample}}/{{depth}}x/metrics/{{sample}}.markdup_metrics.txt",
    params:
        jmem=java_mem("markdup"),
    threads: res("markdup", "threads")
    resources:
        mem_mb=res("markdup", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/{{depth}}x/markdup.log",
    shell:
        """
        picard {params.jmem} MarkDuplicates I={input} O={output.bam} M={output.metrics} \
            ASSUME_SORT_ORDER=coordinate CREATE_INDEX=true VALIDATION_STRINGENCY=SILENT 2> {log}
        """
