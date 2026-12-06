#!/usr/bin/env bash
set -euo pipefail
D="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${1:-ORIGINAL_PHYSALIS_9V_FOUR_32_FULL}"
ROOT="$(cd -- "$ROOT" && pwd)"
python3 "$D/NekPhysalis_stage9V_verify_32.py" check --out "$ROOT"
mapfile -t CASES < <(python3 - "$ROOT/QH_PAIR.json" <<'PY'
import json,sys
with open(sys.argv[1]) as f:
    for n in json.load(f): print(n)
PY
)
for C in "${CASES[@]}"; do
    (
      cd -- "$ROOT/$C"
      if [[ -e QH_COMPLETE || -e ST9V_JOB_ID || -e .nek_qh || -e nek5000 || -e ne_coeff_history.dat || -e qh_build.log ]]; then
          echo "SKIP $C: previously submitted or run; create a new directory for any retry"
          exit 0
      fi
      # Keep the same default Slurm resource policy as 9R.
      JOB="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable set.slurm)"
      printf '%s\n' "$JOB" > ST9V_JOB_ID
      echo "$C: $JOB"
    )
done
