# capture-qc

Hybrid-capture QC pipeline with **UMI duplex consensus**. It produces a QC workbook in the layout of Twist Bioscience's in-house QC report. The pipeline is written in Snakemake and runs from a single Docker or Singularity/Apptainer container.

## What it does

```
FASTQ R1/R2 (UMIs in read name, e.g. ...:1045:GNCCTCT+NCGTTGT)
  │  downsample (exact, paired, nested, fixed seed) – raw FASTQ read once
  ├─► 150x   : FastqToBam(RX) → bwa-mem2 → ZipperBams → MarkDuplicates → CollectHsMetrics
  └─► 20000x : same as above, plus
               GroupReadsByUmi (Paired) → CallDuplexConsensusReads → re-align
               → [FilterConsensusReads, optional] → CollectHsMetrics
               CollectDuplexSeqMetrics (family sizes, on baits)
  report: capture_qc_report.xlsx + flat TSVs
```

**Downsampling.** For depth *X*, the number of read pairs is `round(bait_territory × X / 300)`. This is Twist's convention: for example, 44,199 bp × 20,000 / 300 = 2,946,600 pairs. Only the downsampled reads are aligned. All depths come from a single random draw, so smaller depths are subsets of larger ones, and each raw FASTQ is decompressed only twice, once to count and once to write.

**UMIs.** Illumina BCL Convert writes the dual UMIs into the read name. `fgbio FastqToBam --extract-umis-from-read-names` copies them to the `RX` tag as `AAAAAAA-BBBBBBB`, which is the format duplex grouping needs. No reads are trimmed.

### Report sheets (`results/report/capture_qc_report.xlsx`)

| Sheet | Content |
|---|---|
| `150x`, `20000x` | Picard CollectHsMetrics. The columns match the Twist sheet. Rows are `<sample>_<X>x.markdup` (standard dedup) and `<sample>_<X>x_dx_consensus` (duplex consensus). |
| `Downsampling` | Raw vs. wanted/actual read pairs, a pass flag, and the raw/wanted ratio |
| `Duplex Efficiency` | Approximation; see the Notes sheet. Twist's exact algorithm isn't public. |
| `Family sizes` | fgbio duplex family sizes (AB/BA), plus the single-strand fraction |
| `Notes` | Definitions |

The Twist "Off target" sheet (specific vs. non-specific off-target) is not reproduced because it relies on Twist's in-house algorithm.

Flat TSVs that hold all Picard columns are written next to the xlsx: `hs_metrics.tsv`, `downsampling.tsv`, `duplex_efficiency.tsv` and `duplex_family_sizes.tsv`.

## Getting the container

```bash
# A) pull the image built by GitHub Actions (on every push to main)
singularity pull capture-qc.sif docker://ghcr.io/nichku/capture-qc:main

# B) build with Apptainer/Singularity directly from the repo (no Docker needed)
apptainer build capture-qc.sif container/Singularity.def

# C) build with Docker
docker build -f container/Dockerfile -t capture-qc .
```

If the GHCR package is private, either make it public in the package settings or run `singularity remote login` first.

## Running

```bash
# 1. get a config + sample sheet to edit
singularity exec -B "$PWD" capture-qc.sif umiqc --init myrun/
#    edit myrun/config.yaml (reference.fasta, probes_bed, targets_bed, depths, resources)
#    edit myrun/samples.tsv  (sample, fastq_1, fastq_2 [, probes_bed, targets_bed])

# 2. run (all paths must be visible inside the container -> bind them)
singularity exec -B "$PWD",/data,/refs capture-qc.sif \
    umiqc -c myrun/config.yaml -d myrun -j 16 -m 64

# dry run
singularity exec -B "$PWD",/data,/refs capture-qc.sif umiqc -c myrun/config.yaml -d myrun -n
```

* `-j/--cores` and `-m/--mem-gb` cap the total CPU and memory in use. Per-step threads and memory are set in the `resources:` section of the config.
* Extra Snakemake arguments go after `--`. For example, `-- --forceall` forces everything to rerun, and `-- --executor slurm` submits each step as a cluster job. The executor needs the plugin installed.
* **Reference index:** build it yourself once, before the first run: `singularity exec capture-qc.sif bwa-mem2 index hg19.fa` (about 1 hour and ~64 GB RAM, single-threaded). The pipeline stops with a clear message if the index is missing. It creates `hg19.fa.fai` and `hg19.dict` next to the FASTA if they don't exist yet.
* **Memory:** aligning with bwa-mem2 takes about 15 GB. Set `reference.aligner: bwa` (with a `bwa index`) if your nodes are smaller.
* Contig names in the BED files must match the reference. Twist BEDs use `chr1`, so use a UCSC-style hg19 rather than GRCh37 with `1`.

### On a Slurm cluster

The simplest approach is to run the whole pipeline as a single Slurm job inside the container:

```bash
SIF=/path/to/capture-qc.sif BINDS=/data,/refs \
    sbatch --cpus-per-task=16 --mem=64G slurm/run_capture_qc.sbatch myrun/config.yaml myrun
```

The job passes its CPU and memory allocation to `umiqc`. Snakemake then runs as many steps in parallel as fit.

### Several panels in one run

Add `probes_bed` and `targets_bed` columns to `samples.tsv`. Each sample is then downsampled against its own bait territory.

## Configuration highlights (`config/config.yaml`)

| key | default | meaning |
|---|---|---|
| `downsampling.depths` | `[150, 20000]` | HsMetrics depths |
| `consensus_depths` | `[20000]` | depths at which the UMI duplex branch runs |
| `downsampling.seed` | `42` | reproducible subsampling |
| `consensus.min_reads` | `"1"` (= 1 1 1) | duplex consensus needs at least 1 read on each strand |
| `consensus.filter` | `false` | run FilterConsensusReads (off = matches Twist dx_consensus) |
| `consensus.duplex_metrics_intervals` | `baits` | family sizes counted on baits / targets / none |
| `keep_bams` | `false` | keep the final markdup/consensus BAMs |

## Outputs

```
results/
  report/capture_qc_report.xlsx  (+ TSVs)
  <sample>/metrics/<sample>.downsampling.tsv
  <sample>/<X>x/metrics/*.hs_metrics.txt, *.markdup_metrics.txt,
                        *.duplex_family_sizes.txt, *.duplex_yield_metrics.txt, ...
  logs/
```

Intermediate FASTQs and BAMs are deleted automatically.

## Testing

```bash
singularity exec capture-qc.sif bash test/run_test.sh   # synthetic 20k read pairs, ~1 min
```
