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
if [[ -e verified_baseline.py ]]; then
  git -C "$REPO" show "$COMMIT:$SRC" | cmp - verified_baseline.py
else
  git -C "$REPO" show "$COMMIT:$SRC" > verified_baseline.py.tmp
  mv verified_baseline.py.tmp verified_baseline.py
fi
[[ ! -e results && ! -e logs ]] || { echo "Audit directories already exist; use fresh directory"; exit 1; }
python -c 'import numpy, scipy, pandas, pymech'
mkdir -p results logs
printf '%s\n' "$COMMIT" > results/source_commit.txt
sha256sum verified_baseline.py > results/verified_baseline.sha256
printf 'REPO=%s\nU20_ROOT=%s\nBF_ROOT=%s\n' "$REPO" "$U20_ROOT" "$BF_ROOT" > results/input_paths.txt
sbatch --parsable --export=ALL audit.slurm
