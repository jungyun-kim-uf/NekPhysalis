#!/usr/bin/env bash
set -euo pipefail
CODE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="$(cd "$1" && pwd)"
python3 "$CODE/Stage10C.py" check --out "$OUT"
test ! -e "$OUT/TC_COMPLETE"
test ! -e "$OUT/TC_JOB_ID"
if compgen -G "$OUT/T[24]0000_*.json" >/dev/null; then
  echo "Existing worker results; use a fresh output directory." >&2
  exit 1
fi
mkdir "$OUT/.TC_SUBMIT_LOCK" || { echo "Submission lock exists; inspect queue and logs before any retry." >&2; exit 1; }
JOB="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable --output="$OUT/slurm-%j.out" --error="$OUT/slurm-%j.err" --chdir="$OUT" "$CODE/run_Stage10C.slurm" "$CODE" "$OUT")"
printf '%s\n' "$JOB" > "$OUT/TC_JOB_ID"
echo "Stage10C submitted: $JOB"
