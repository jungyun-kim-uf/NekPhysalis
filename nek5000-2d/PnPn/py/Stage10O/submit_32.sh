#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 || $# == 5 ]] || { echo "Usage: $0 VERIFIED_9R_ROOT BF_P24_XUP NEW_ROOT [STEPS PULSE_STEP]" >&2; exit 2; }
export O_CODE="$(cd "$(dirname "$0")" && pwd -P)"
base="$(realpath -e "$1")"
bf="$(realpath -e "$2")"
out="$(realpath -m "$3")"
steps="${4:-20400}"; pulse="${5:-20000}"
export O_PYTHON="$(command -v python3)"
"$O_PYTHON" -c 'import numpy, scipy, threadpoolctl'
test -s "$bf"
[[ ! -e "$out" ]] || { echo "Output exists: $out" >&2; exit 2; }
# Preflight all inputs before any job is submitted.
"$O_PYTHON" "$O_CODE/prepare_O.py" --baseline "$base" --out "$out" --steps "$steps" --pulse "$pulse"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX SBATCH_NODES SBATCH_NTASKS SBATCH_NTASKS_PER_NODE SBATCH_CPUS_PER_TASK SBATCH_JOB_NAME SBATCH_OUTPUT SBATCH_ERROR SBATCH_EXPORT SBATCH_CHDIR
export O_SCRIPT=model_O.py
id=$(sbatch --parsable --export=ALL --chdir="$out" --job-name=O1_MODEL --output="$out/O1_MODEL-%j.out" --error="$out/O1_MODEL-%j.err" "$O_CODE/offline.slurm" --bf "$bf" --reference "$base/bf_reference_t0p4.npz" --out "$out/O1_MODEL")
printf '%s %s\n' O1_MODEL "$id" | tee -a "$out/jobs.txt"
export O_SCRIPT=transmission_O.py
id=$(sbatch --parsable --export=ALL --chdir="$out" --job-name=O2A_TRANSMISSION --output="$out/O2A_TRANSMISSION-%j.out" --error="$out/O2A_TRANSMISSION-%j.err" "$O_CODE/offline.slurm" --baseline "$base" --out "$out/O2A_TRANSMISSION")
printf '%s %s\n' O2A_TRANSMISSION "$id" | tee -a "$out/jobs.txt"
for name in O3_CONTROL O3_PLUS O3_MINUS; do
 id=$(sbatch --parsable --chdir="$out/$name" "$out/$name/set.slurm")
 printf '%s %s\n' "$name" "$id" | tee -a "$out/jobs.txt"
done
