# Collect all metrics into the Twist-style workbook + flat TSVs.
import json


def report_inputs(wc):
    files = []
    for s in SAMPLES:
        files.append(f"{OUT}/{s}/metrics/{s}.downsampling.tsv")
        for d in DEPTHS:
            files.append(f"{OUT}/{s}/{d}x/metrics/{s}.markdup.hs_metrics.txt")
        for d in CONS_DEPTHS:
            files.append(f"{OUT}/{s}/{d}x/metrics/{s}.consensus.hs_metrics.txt")
            files.append(f"{OUT}/{s}/{d}x/metrics/{s}.duplex_family_sizes.txt")
    return files


def manifest():
    m = {"depths": DEPTHS, "consensus_depths": CONS_DEPTHS, "samples": {}}
    for s in SAMPLES:
        m["samples"][s] = {
            "downsampling": f"{OUT}/{s}/metrics/{s}.downsampling.tsv",
            "hs": {
                str(d): {
                    "markdup": f"{OUT}/{s}/{d}x/metrics/{s}.markdup.hs_metrics.txt",
                    "consensus": f"{OUT}/{s}/{d}x/metrics/{s}.consensus.hs_metrics.txt" if d in CONS_DEPTHS else None,
                }
                for d in DEPTHS
            },
            "family_sizes": {str(d): f"{OUT}/{s}/{d}x/metrics/{s}.duplex_family_sizes.txt" for d in CONS_DEPTHS},
        }
    return json.dumps(m)


rule report:
    input:
        report_inputs,
    output:
        xlsx=f"{OUT}/report/capture_qc_report.xlsx",
        hs=f"{OUT}/report/hs_metrics.tsv",
        manifest=f"{OUT}/report/manifest.json",
    params:
        manifest=manifest(),
        script=workflow.source_path("../scripts/make_report.py"),
        tsv_dir=f"{OUT}/report",
    resources:
        mem_mb=res("report", "mem_mb"),
    log:
        f"{OUT}/logs/report.log",
    run:
        Path(output.manifest).write_text(params.manifest)
        shell(
            "python {params.script} --manifest {output.manifest} --xlsx {output.xlsx} "
            "--tsv-dir {params.tsv_dir} 2> {log}"
        )
