#!/usr/bin/env bash
# Batch-process a root directory containing case_* ShengBTE output directories.
# Usage: examples/run_batch.sh /path/to/cases [jobs] [output.csv]
set -euo pipefail
cd "$(dirname "$0")/.."
PYTHON="${PYTHON:-python}"
CASES_ROOT="${1:?usage: $0 <cases_root> [jobs] [output.csv]}"
JOBS="${2:-4}"
OUT="${3:-coh_results.csv}"
"$PYTHON" batch_coh.py "$CASES_ROOT" -o "$OUT" --pattern 'case_*' --jobs "$JOBS"
