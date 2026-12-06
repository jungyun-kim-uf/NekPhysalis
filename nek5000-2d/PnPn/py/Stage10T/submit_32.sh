#!/usr/bin/env bash
set -euo pipefail
[[ $# == 2 || $# == 4 ]] || { echo "Usage: $0 VERIFIED_9R NEW_ROOT [STEPS ACTIVATION]" >&2; exit 2; }
code="$(cd "$(dirname "$0")" && pwd -P)"
base="$(realpath -e "$1")"
out="$(realpath -m "$2")"
steps="${3:-20000}"
start="${4:-18000}"
[[ ! -e "$out" ]] || { echo "Output exists: $out" >&2; exit 2; }
python3 -c 'import numpy, scipy, threadpoolctl'
python3 "$code/prepare_T.py" --baseline "$base" --out "$out" --steps "$steps" --activation "$start"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX SBATCH_NODES SBATCH_NTASKS SBATCH_NTASKS_PER_NODE SBATCH_CPUS_PER_TASK SBATCH_JOB_NAME SBATCH_OUTPUT SBATCH_ERROR SBATCH_EXPORT SBATCH_CHDIR
printf 'job_id case\n' > "$out/jobs.txt"
for name in T1_TWO_SHELL T2_FOUR_SHELL; do
  id=$(sbatch --parsable --chdir="$out/$name" --nodes=1 --ntasks=32 --ntasks-per-node=32 --cpus-per-task=1 "$out/$name/set.slurm")
  printf '%s %s\n' "$id" "$name" | tee -a "$out/jobs.txt"
done
