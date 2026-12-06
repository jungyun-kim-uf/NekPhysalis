#!/usr/bin/env bash
set -euo pipefail
ROOT="${1:?Specify the generated Stage9Y root}"
cd "$ROOT/P8_Y_NATIVE"
test ! -e SY_JOB_ID && test ! -e SY_COMPLETE && test ! -e .nek_qh
sha256sum -c QH_INPUT_SHA256.txt >/dev/null
bash -n set.slurm
job=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable --account=ccmt --qos=ccmt set.slurm)
printf '%s\n' "$job" > SY_JOB_ID
printf 'Submitted Stage9Y native diagnostic: %s\n' "$job"
