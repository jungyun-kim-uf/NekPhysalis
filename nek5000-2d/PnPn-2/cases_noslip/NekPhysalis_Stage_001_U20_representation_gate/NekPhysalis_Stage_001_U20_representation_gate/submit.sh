#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
: "${REPO:?Set REPO to existing NekPhysalis git checkout}"
: "${U20_ROOT:?Set U20_ROOT to original U20 results directory}"
: "${BF_ROOT:?Set BF_ROOT to original BF P24 case directory}"
REPO=$(realpath "$REPO"); U20_ROOT=$(realpath "$U20_ROOT"); BF_ROOT=$(realpath "$BF_ROOT")
export REPO U20_ROOT BF_ROOT
COMMIT=238b947e15d144fbf0eae413d97a657f36bcdbcc
SRC=nek5000-2d/PnPn-2/verification/postprocessing/NekPhysalis_baseline_verification.py
[[ ! -e verified_baseline.py ]] || { echo 'verified_baseline.py already exists; use a fresh Stage001 directory'; exit 1; }
git -C "$REPO" show "$COMMIT:$SRC" > verified_baseline.py.tmp
mv verified_baseline.py.tmp verified_baseline.py
python -c 'import numpy, scipy, pandas, pymech'
mkdir -p results logs
printf '%s\n' "$COMMIT" > results/source_commit.txt
sha256sum verified_baseline.py > results/verified_baseline.sha256
printf 'REPO=%s\nU20_ROOT=%s\nBF_ROOT=%s\n' "$REPO" "$U20_ROOT" "$BF_ROOT" > results/input_paths.txt
sbatch --export=ALL stage001.slurm
