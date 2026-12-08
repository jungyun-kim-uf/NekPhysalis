#!/bin/bash
#SBATCH --job-name=U15U11P08
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err
# Stage15U11 logging wrapper; raw diagnostics preserved.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
read -r start end dt < <(python3 -c 'import json; m=json.load(open("CASE_META.json")); print(m["start_step"],m["start_step"]+m["benchmark_steps"],m["dt"])')
[[ ${RUN_MODE:-benchmark} == benchmark ]] || { echo "U11 is fixed end-time validation only" >&2; exit 2; }
raw="slurm_${SLURM_JOB_ID:?}.raw.log"
[[ ! -e "$raw" ]] || { echo "Raw log already exists: $raw" >&2; exit 2; }
echo "Detailed stdout: $raw; stderr: slurm_${SLURM_JOB_ID}.err"
set +e
bash set.raw.slurm | tee "$raw" | python3 -u tools/nek_progress.py --start "$start" --end "$end" --dt "$dt"
rc=("${PIPESTATUS[@]}")
set -e
for code in "${rc[@]}"; do
 if (( code != 0 )); then
  echo "Run/log pipeline failed: ${rc[*]} (solver, tee, view); inspect $raw and .err" >&2
  tail -n 25 "$raw" >&2 || true
  exit "$code"
 fi
done
echo "Original execution script completed successfully; consult raw regression report for candidate acceptance."
