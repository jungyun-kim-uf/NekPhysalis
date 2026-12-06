#!/usr/bin/env bash
set -euo pipefail
root="${1:?Usage: submit_Stage10D.sh OUT}"
cd "$root/P8_D_NATIVE"
test -s QH_READY && test -s ../QH_PAIR_READY
test ! -e TD_COMPLETE && test ! -e .nek_qh && test ! -e nek5000
sha256sum -c QH_INPUT_SHA256.txt >/dev/null
env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch set.slurm
