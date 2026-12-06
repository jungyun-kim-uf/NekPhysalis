#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(realpath "${1:-ORIGINAL_PHYSALIS_9U_FOUR_32_FULL}")"
python3 "$HERE/NekPhysalis_stage9U_masked_defect_32.py" check --out "$ROOT"
mapfile -t cases < <(python3 - "$ROOT/QH_PAIR.json" <<'PY2'
import json,sys
for name in json.load(open(sys.argv[1])): print(name)
PY2
)
((${#cases[@]}>0)) || exit 2
for c in "${cases[@]}"; do
    for marker in .nek_qh nek5000 ne_coeff_history.dat QH_COMPLETE SU9U_JOB_ID; do
        if [[ -e "$ROOT/$c/$marker" ]]; then
            echo "Not fresh: $ROOT/$c/$marker" >&2; exit 2
        fi
    done
    bash -n "$ROOT/$c/set.slurm"
done
for c in "${cases[@]}"; do
    (
       cd "$ROOT/$c"
       job=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable set.slurm)
       printf '%s\n' "$job" > SU9U_JOB_ID
       printf '%s %s\n' "$c" "$job"
    )
done
