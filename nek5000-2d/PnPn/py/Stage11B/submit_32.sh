#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="$(realpath "${1:?baseline root required}")"
OUT="$(realpath -m "${2:?new output root required}")"
MODE="${3:-dg}"
case "$MODE" in dg|continuous) ;; *) echo "mode must be dg or continuous" >&2; exit 2;; esac
test -d "$BASE"
mkdir "$OUT"
id=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable --job-name="E11_${MODE}" --output="$OUT/slurm-%j.out" --error="$OUT/slurm-%j.err" "$HERE/run_32.slurm" "$HERE" "$BASE" "$OUT" "$MODE")
printf '%s\n' "$id" | tee "$OUT/jobs.txt"
