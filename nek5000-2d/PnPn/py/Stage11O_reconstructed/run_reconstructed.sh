#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
tag="${1:-O6O7_new}"
python3 smoke_11O_rebuilt.py
python3 steady_11O_rebuilt.py --name "${tag}_O6" --degree 8 --pdegree 6 --modes 24 --nr 65 --q 2.4 --transfer l2 --feedback coefficient
python3 transient_11O_rebuilt.py --name "${tag}_O7" --degree 8 --pdegree 6 --modes 24 --nr 65 --step 0.004 --steps 100 --mature "results/${tag}_O6/last.npz" --cold
