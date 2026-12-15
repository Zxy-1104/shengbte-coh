#!/usr/bin/env bash
# Run a single case (the included Si 8x8x8 validation fixture)
set -euo pipefail
cd "$(dirname "$0")/.."
PYTHON="${PYTHON:-python}"
"$PYTHON" coh.py tests/data/si8
# JSON-only output for machine parsing:
"$PYTHON" coh.py tests/data/si8 --quiet
