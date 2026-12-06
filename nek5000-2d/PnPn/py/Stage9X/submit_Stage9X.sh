#!/usr/bin/env bash
set -euo pipefail
ROOT="${1:?Specify the generated Stage9X root}"
cd "$ROOT/P8_X_NATIVE"
test ! -e SX_JOB_ID && test ! -e SX_COMPLETE && test ! -e .nek_qh
sha256sum -c QH_INPUT_SHA256.txt >/dev/null
bash -n set.slurm
job=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable set.slurm)
printf '%s\n' "$job" > SX_JOB_ID
printf 'Submitted Stage9X native diagnostic: %s\n' "$job"
