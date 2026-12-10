# Downsample raw FASTQs to every configured depth in a single pass.


rule downsample:
    input:
        r1=lambda wc: SAMPLES[wc.sample]["r1"],
        r2=lambda wc: SAMPLES[wc.sample]["r2"],
        territory=lambda wc: f"{OUT}/panels/{panel_of(wc)}/bait_territory.txt",
    output:
        r1=temp(expand(f"{OUT}/{{{{sample}}}}/{{depth}}x/fastq/{{{{sample}}}}_R1.fastq.gz", depth=DEPTHS)),
        r2=temp(expand(f"{OUT}/{{{{sample}}}}/{{depth}}x/fastq/{{{{sample}}}}_R2.fastq.gz", depth=DEPTHS)),
        tsv=f"{OUT}/{{sample}}/metrics/{{sample}}.downsampling.tsv",
    params:
        depths=" ".join(map(str, DEPTHS)),
        bpp=config["downsampling"].get("bases_per_pair", 300),
        seed=config["downsampling"].get("seed", 42),
        script=workflow.source_path("../scripts/downsample.py"),
    threads: res("downsample", "threads")
    resources:
        mem_mb=res("downsample", "mem_mb"),
    log:
        f"{OUT}/logs/{{sample}}/downsample.log",
    shell:
        """
        python {params.script} --r1 {input.r1} --r2 {input.r2} --sample {wildcards.sample} \
            --territory {input.territory} --depths {params.depths} \
            --out-r1 {output.r1} --out-r2 {output.r2} \
            --bases-per-pair {params.bpp} --seed {params.seed} --threads {threads} \
            --tsv {output.tsv} 2> {log}
        """
