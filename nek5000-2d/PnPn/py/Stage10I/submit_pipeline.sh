#!/usr/bin/env bash
# Submit only after inspecting the README; never overwrite original cases.
set -euo pipefail
if [[ $# != 4 ]]; then
  echo "Usage: $0 9R_ROOT 10B_ROOT 10D_ROOT NEW_OUTPUT_ROOT" >&2
  exit 2
fi
CODE="$(cd "$(dirname "$0")" && pwd)"
BASE="$(realpath -e "$1")"
export I10_B="$(realpath -e "$2")" I10_D="$(realpath -e "$3")"
ROOT="$(realpath -m "$4")"
[[ ! -e "$ROOT" ]] || { echo "Output exists: $ROOT" >&2; exit 2; }
mkdir -p "$ROOT"
export I10_CODE="$CODE" G10_CODE="$CODE"
export I10_OUT="$ROOT/actual_residual"
python3 "$CODE/capture.py" --previous "$BASE" --out "$ROOT/smoke" --steps 10
python3 "$CODE/capture.py" --previous "$BASE" --out "$ROOT/full" --steps 40000
submit() {
    local x
    x="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable "$@")"
    x="${x%%;*}"
    [[ "$x" =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch result: $x" >&2; return 1; }
    printf '%s\n' "$x"
}
SMOKE="$ROOT/smoke/P8_G_VECTOR_10"
FULL="$ROOT/full/P8_G_VECTOR_40000"
j1="$(submit --chdir="$SMOKE" "$SMOKE/set.slurm")"
echo "smoke=$j1" | tee -a "$ROOT/jobs.txt"
export G10_CAPTURE="$SMOKE" G10_AUDIT_OUT="$ROOT/smoke_audit.json"
j2="$(submit --chdir="$ROOT" --dependency="afterok:$j1" "$CODE/audit_capture.slurm")"
echo "smoke_audit=$j2" | tee -a "$ROOT/jobs.txt"
j3="$(submit --chdir="$FULL" --dependency="afterok:$j2" "$FULL/set.slurm")"
echo "full=$j3" | tee -a "$ROOT/jobs.txt"
export G10_CAPTURE="$FULL" G10_AUDIT_OUT="$ROOT/full_audit.json" I10_CAPTURE="$FULL"
j4="$(submit --chdir="$ROOT" --dependency="afterok:$j3" "$CODE/audit_capture.slurm")"
echo "full_audit=$j4" | tee -a "$ROOT/jobs.txt"
j5="$(submit --chdir="$ROOT" --dependency="afterok:$j4" "$CODE/Stage10I.slurm")"
echo "actual_residual_array=$j5" | tee -a "$ROOT/jobs.txt"
