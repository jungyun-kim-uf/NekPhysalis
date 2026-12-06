#!/usr/bin/env bash
# Stage10K independent offline solver submission, no new CFD capture or dependencies.
set -euo pipefail
if [[ $# -ne 4 ]]; then
  echo "Usage: $0 10B_ROOT 10D_ROOT 10J_ROOT NEW_ROOT" >&2
  exit 2
fi
export K10_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export K10_B="$(realpath -e "$1")" K10_D="$(realpath -e "$2")"
JROOT="$(realpath -e "$3")"
export K10_CAPTURE="$JROOT/full/P8_G_VECTOR_40000"
export K10_OUT="$(realpath -m "$4")"
export K10_PYTHON="$(command -v python3)"
"$K10_PYTHON" -c 'import numpy, scipy, threadpoolctl'
test -s "$K10_B/TB_REFERENCE_SHA256.txt"
test -s "$K10_D/TD_native_fields.npz"
test "$(cat "$K10_CAPTURE/QH_COMPLETE")" = "40000 32"
test -s "$K10_CAPTURE/TG_COMPLETE"
"$K10_PYTHON" - "$JROOT/full_audit.json" <<'PY'
import json,sys
r=json.load(open(sys.argv[1]))
assert {"19998","19999","20000","20001","20002","39998","39999","40000"} <= set(r["samples"])
assert all(x["pressure_rhs_relative"]<1e-3 for x in r["samples"].values())
PY
[[ ! -e "$K10_OUT" ]] || { echo "Output exists; choose a new path: $K10_OUT" >&2; exit 2; }
command -v sbatch >/dev/null
mkdir -p "$K10_OUT"
id="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION -u SBATCH_DEPENDENCY -u SBATCH_ARRAY_INX \
 sbatch --parsable --export=ALL --chdir="$K10_OUT" --array=0-4%5 "$K10_CODE/Stage10K.slurm")"
printf 'array=%s\n' "$id" | tee "$K10_OUT/jobs.txt"
