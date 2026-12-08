#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
: "${REPO:?Set REPO}" "${U20_ROOT:?Set U20_ROOT}"
NEK_BASE=${NEK_BASE:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}
NEK_BASE=$(realpath "$NEK_BASE"); PYTHON_BIN=$(command -v python)
export NEK_BASE PYTHON_BIN
"$PYTHON_BIN" -c 'import numpy, scipy, pandas, pymech'
COMMIT=238b947e15d144fbf0eae413d97a657f36bcdbcc
SRC=nek5000-2d/PnPn-2/verification/postprocessing/NekPhysalis_baseline_verification.py
if [[ ! -e verified_baseline.py ]]; then git -C "$REPO" show "$COMMIT:$SRC" >verified_baseline.py; else git -C "$REPO" show "$COMMIT:$SRC" | cmp - verified_baseline.py; fi
python prepare_probes.py --repo "$REPO" --u20-root "$U20_ROOT" "$@"
(cd probes && sha256sum -c INPUT_SHA256SUMS.txt > ../probe_input_verification.log)
dep=()
if [[ -n "${AUDIT_JOB_ID:-}" ]]; then
  [[ "$AUDIT_JOB_ID" =~ ^[0-9]+$ ]] || { echo "Invalid audit job id"; exit 1; }
  dep=("--dependency=afterany:$AUDIT_JOB_ID")
fi
for c in probes/P12_rigid probes/P12_extension probes/P16_rigid probes/P16_extension; do
  (cd "$c"; sbatch "${dep[@]}" --export=ALL probe.slurm)
done
