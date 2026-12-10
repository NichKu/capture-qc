#!/usr/bin/env bash
#SBATCH --job-name=capture-qc
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=capture-qc_%j.log
# First run only (builds the hg19 bwa-mem2 index): use --mem=80G, or set
# reference.aligner: bwa in the config to stay under ~16G.
#
# Usage:  sbatch slurm/run_capture_qc.sbatch /path/to/myrun/config.yaml /path/to/myrun
set -euo pipefail

CONFIG="$(readlink -f "${1:?config.yaml required}")"
WORKDIR="$(readlink -f "${2:-$(dirname "$CONFIG")}")"
SIF="${SIF:-$HOME/containers/capture-qc.sif}"      # override: SIF=/path/capture-qc.sif sbatch ...
BINDS="${BINDS:-}"                                  # extra bind paths, e.g. BINDS=/data,/refs

module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true
RUNTIME=$(command -v apptainer || command -v singularity)

MEM_GB=$(( ${SLURM_MEM_PER_NODE:-65536} / 1024 ))
exec "$RUNTIME" exec ${BINDS:+-B "$BINDS"} -B "$WORKDIR" "$SIF" \
    umiqc -c "$CONFIG" -d "$WORKDIR" -j "${SLURM_CPUS_PER_TASK:-16}" -m "$MEM_GB"
