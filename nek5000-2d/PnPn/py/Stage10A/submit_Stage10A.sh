#!/bin/bash
set -euo pipefail
CODE="$(cd "$(dirname "$0")" && pwd)"
OUT="$(cd "${1:?usage: submit_Stage10A.sh OUTPUT_DIRECTORY}" && pwd)"
python3 "$CODE/Stage10A.py" check --out "$OUT"
test ! -e "$OUT/TA_JOB_ID" || { echo "Already submitted; inspect job and use a fresh output directory"; exit 1; }
test ! -e "$OUT/TA_COMPLETE"
shopt -s nullglob
files=("$OUT"/*_fields.npz)
test "${#files[@]}" = 0 || { echo "Existing worker outputs; use a fresh output directory"; exit 1; }
job=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable --output="$OUT/slurm-%j.out" --error="$OUT/slurm-%j.err" "$CODE/set.slurm" "$CODE" "$OUT")
printf '%s\n' "$job" > "$OUT/TA_JOB_ID"
echo "$job"
