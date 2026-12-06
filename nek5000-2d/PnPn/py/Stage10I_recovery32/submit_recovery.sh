#!/usr/bin/env bash
# Immutable fresh cases, 32 CPUs each. No safety-only dependency.
set -euo pipefail
if [[ $# -lt 4 || $# -gt 5 ]]; then
  echo "Usage: $0 9R_ROOT 10B_ROOT 10D_ROOT NEW_ROOT [both|full|smoke|prepare]" >&2
  exit 2
fi
MODE="${5:-both}"
case "$MODE" in both|full|smoke|prepare) ;; *) echo "Invalid mode: $MODE" >&2; exit 2;; esac
CODE="$(cd "$(dirname "$0")" && pwd -P)"
BASE="$(realpath -e "$1")"
export I10_B="$(realpath -e "$2")" I10_D="$(realpath -e "$3")"
ROOT="$(realpath -m "$4")"
[[ ! -e "$ROOT" ]] || { echo "Output exists: $ROOT" >&2; exit 2; }
export G10_CODE="$CODE" J10_CODE="$CODE"
export J10_OUT="$ROOT/actual_residual"
export J10_Q="${J10_Q:-48}"
# Verify Python dependencies and immutable inputs before submitting.
python3 -c 'import numpy, scipy, threadpoolctl'
test -f "$I10_B/TB_REFERENCE_SHA256.txt"
test -f "$I10_D/TD_native_fields.npz"
mkdir -p "$ROOT"
SMOKE="$ROOT/smoke/P8_G_VECTOR_10"
FULL="$ROOT/full/P8_G_VECTOR_40000"
if [[ "$MODE" != full ]]; then
    python3 "$CODE/capture.py" --previous "$BASE" --out "$ROOT/smoke" --steps 10
fi
if [[ "$MODE" != smoke ]]; then
    python3 "$CODE/capture.py" --previous "$BASE" --out "$ROOT/full" --steps 40000
fi
if [[ "$MODE" == prepare ]]; then
    echo "PREP ONLY: no Slurm submission. Use fresh root for execution."
    exit 0
fi
command -v sbatch >/dev/null
submit() {
    local x
    x="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION \
       -u SBATCH_DEPENDENCY -u SBATCH_ARRAY_INX \
       sbatch --parsable --export=ALL --kill-on-invalid-dep=yes "$@")"
    x="${x%%;*}"
    [[ "$x" =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch result: $x" >&2; return 1; }
    printf '%s\n' "$x"
}
logjob(){ printf '%s=%s\n' "$1" "$2" | tee -a "$ROOT/jobs.txt"; }
# Submit the independent captures first; no dependency between them.
if [[ "$MODE" != full ]]; then
    j1="$(cd "$SMOKE" && submit --chdir="$SMOKE" "$SMOKE/set.slurm")"
    logjob smoke "$j1"
fi
if [[ "$MODE" != smoke ]]; then
    j3="$(cd "$FULL" && submit --chdir="$FULL" "$FULL/set.slurm")"
    logjob full "$j3"
fi
if [[ "$MODE" != full ]]; then
    export G10_CAPTURE="$SMOKE" G10_AUDIT_OUT="$ROOT/smoke_audit.json"
    j2="$(submit --chdir="$ROOT" --dependency="afterok:$j1" "$CODE/audit_capture.slurm")"
    logjob smoke_audit "$j2"
fi
if [[ "$MODE" != smoke ]]; then
    export G10_CAPTURE="$FULL" G10_AUDIT_OUT="$ROOT/full_audit.json"
    export J10_CAPTURE="$FULL" J10_AUDIT="$G10_AUDIT_OUT"
    j4="$(submit --chdir="$ROOT" --dependency="afterok:$j3" "$CODE/audit_capture.slurm")"
    logjob full_audit "$j4"
    # Reserve one slot for the independent smoke lane when it was requested.
    # full mode uses five simultaneous candidates; both mode uses at most 4+1.
    limit=5; [[ "$MODE" != both ]] || limit=4
    j5="$(submit --chdir="$ROOT" --array="0-4%$limit" --dependency="afterok:$j4" "$CODE/Stage10J.slurm")"
    logjob actual_residual_array "$j5"
fi
