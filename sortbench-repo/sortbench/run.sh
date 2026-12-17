#!/usr/bin/env bash
# Build if needed, run the benchmark, then analyse. One command.
#
#   ./run.sh                 full grid, 5 instances per cell: about 15 minutes
#   ./run.sh 3 3             quick pass: 3 instances, 3 timed repetitions
#
# Needs NumPy, pandas and SciPy for the analysis step.
set -euo pipefail
cd "$(dirname "$0")"

INSTANCES=${1:-5}
REPS=${2:-3}

[ -x ./sortbench ] || ./build.sh
./sortbench --out results.csv --instances "$INSTANCES" --reps "$REPS" --warmups 1
python3 analyze.py results.csv
