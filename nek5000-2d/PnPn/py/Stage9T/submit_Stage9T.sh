#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${1:-ORIGINAL_PHYSALIS_9T_FOUR_32_FULL}"
ROOT="$(cd "$ROOT" && pwd)"
python3 "$HERE/NekPhysalis_stage9T_four_32.py" check --out "$ROOT"
cases=(P8_T_BDF_EXPLICIT P8_T_VISCOUS P8_T_BOTH_HARD P8_T_BOTH_SMOOTH)
# Before submitting any job, ensure all cases are fresh.
for name in "${cases[@]}"; do
    d="$ROOT/$name"
    for marker in .nek_qh nek5000 ne_coeff_history.dat QH_COMPLETE ST9T_JOB_ID; do
        [[ ! -e "$d/$marker" ]] || { echo "Not fresh: $d/$marker" >&2; exit 2; }
    done
done
# Record each accepted job ID immediately; a partial submission is never silently retried.
for name in "${cases[@]}"; do
    (
        cd "$ROOT/$name"
        job="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable set.slurm)"
        printf '%s\n' "$job" > ST9T_JOB_ID
        printf '%s %s\n' "$name" "$job"
    )
done
