#!/usr/bin/env bash
# End-to-end smoke test on a tiny synthetic dataset (needs the tools on PATH,
# e.g. run inside the container:  singularity exec capture-qc.sif bash test/run_test.sh)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="${1:-$HERE/work}"
mkdir -p "$WORK"
python "$HERE/make_test_data.py" "$WORK/data" 20000
cp "$HERE/test_config.yaml" "$HERE/samples.tsv" "$WORK/"
cd "$WORK"
"$HERE/../bin/umiqc" -c test_config.yaml -j "${CORES:-4}" -m "${MEM_GB:-8}"
echo "OK: $WORK/results/report/capture_qc_report.xlsx"
