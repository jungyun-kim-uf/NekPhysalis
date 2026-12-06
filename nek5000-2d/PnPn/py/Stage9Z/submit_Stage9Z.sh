#!/usr/bin/env bash
set -euo pipefail
ROOT="$(realpath "${1:?usage: submit_Stage9Z.sh ROOT}")"
SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/Stage9Z.py"
python3 "$SCRIPT" check --out "$ROOT"
mapfile -t CASES < <(python3 - "$ROOT/QH_PAIR.json" <<'PY'
import sys,json
for case in json.load(open(sys.argv[1])):
    print(case)
PY
)
[[ "${#CASES[@]}" -ge 1 && "${#CASES[@]}" -le 4 ]]
for C in "${CASES[@]}"; do
    D="$ROOT/$C"
    for F in SZ_JOB_ID QH_COMPLETE SZ_COMPLETE nek5000 .nek_qh ne_coeff_history.dat; do
        [[ ! -e "$D/$F" ]] || { echo "Not a fresh case: $D/$F" >&2; exit 1; }
    done
done
for C in "${CASES[@]}"; do
    (
        cd "$ROOT/$C"
        jid="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable set.slurm)"
        printf '%s\n' "$jid" > SZ_JOB_ID
        echo "$C $jid"
    )
done
