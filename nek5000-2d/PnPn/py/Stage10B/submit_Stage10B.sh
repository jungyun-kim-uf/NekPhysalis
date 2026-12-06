#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(realpath "${1:?usage: submit_Stage10B.sh OUTPUT_ROOT}")"
python3 "$HERE/Stage10B.py" check --out "$ROOT"
D="$ROOT/P8_B_RHS_AUDIT"
cd "$D"
for F in TB_JOB_ID QH_COMPLETE TB_COMPLETE .nek_qh nek5000 ne_coeff_history.dat tb_rhs_history.dat; do
  [[ ! -e "$F" ]] || { echo "Not a fresh case: $F" >&2; exit 2; }
done
J=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable set.slurm)
printf '%s\n' "$J" > TB_JOB_ID
echo "Stage10B submitted: $J"
