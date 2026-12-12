#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
[[ -f PREPARED.json ]] || { echo 'Run prepare_cases.py first'; exit 2; }
[[ $# -eq 0 || ( $# -eq 1 && "$1" == --dry-run ) ]] || { echo 'Usage: bash submit_all.sh [--dry-run]'; exit 2; }
while IFS= read -r d; do
 [[ -f "$d/set.usr" && -f "$d/set.slurm" && ! -e "$d/RUN_STARTED" && ! -e "$d/RUN_COMPLETE.json" ]] || { echo "Case unavailable: $d"; exit 2; }
 (cd "$d" && sha256sum -c INPUT_SHA256SUMS.txt >/dev/null)
done < cases.txt
while IFS= read -r d; do
 echo "Submitting $d"
 if [[ ${1:-} != --dry-run ]]; then
 (cd "$d" && env -u NP_CASE_DIR -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION -u SBATCH_ARRAY_INX -u SBATCH_DEPENDENCY sbatch set.slurm)
 fi
done < cases.txt
