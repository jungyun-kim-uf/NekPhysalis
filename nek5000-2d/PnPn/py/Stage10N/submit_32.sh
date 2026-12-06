#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 10D_ROOT 10J_ROOT NEW_ROOT" >&2; exit 2; }
export N_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export N_D="$(realpath -e "$1")"
export N_CAPTURE="$(realpath -e "$2")/full/P8_G_VECTOR_40000"
export N_OUT="$(realpath -m "$3")"
export N_PYTHON="$(command -v python3)"
"$N_PYTHON" -c 'import numpy, scipy, threadpoolctl'
test -s "$N_D/TD_native_fields.npz"
test "$(cat "$N_CAPTURE/QH_COMPLETE")" = "40000 32"
test -s "$N_CAPTURE/TG_COMPLETE"
[[ ! -e "$N_OUT" ]] || { echo "Output exists: $N_OUT" >&2; exit 2; }
mkdir "$N_OUT"
for N_CASE in N0_CONTROL N1_CUT_P10 N2_CUT_P12 N3_PATCH_P10 N4_PATCH_P12; do
 export N_CASE
 id=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION -u SBATCH_DEPENDENCY -u SBATCH_ARRAY_INX sbatch --parsable --export=ALL --chdir="$N_OUT" --job-name="$N_CASE" --output="$N_OUT/$N_CASE-%j.out" --error="$N_OUT/$N_CASE-%j.err" "$N_CODE/run.slurm")
 printf '%s %s\n' "$N_CASE" "$id" | tee -a "$N_OUT/jobs.txt"
done
