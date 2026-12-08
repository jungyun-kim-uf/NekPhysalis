#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
export NP002_ROOT="$PWD"
: "${REPO:=/home/jungyun.kim/NekPhysalis_GitHub}"
: "${NEK_BASE:=/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}"
export REPO NEK_BASE
NEK_BASE=$(realpath "$NEK_BASE"); PYTHON_BIN=$(command -v python); export NEK_BASE PYTHON_BIN
"$PYTHON_BIN" -c 'import numpy, scipy, pandas, pymech'
[[ ! -e probes/LOWP_JOB_ID.txt ]] || { echo 'Already submitted:'; cat probes/LOWP_JOB_ID.txt; exit 1; }
if [[ ${1:-} == --existing ]]; then
  [[ $# == 1 ]] || exit 2
else
  [[ $# == 0 ]] || exit 2
  "$PYTHON_BIN" lowP_addon/prepare_lowP.py --repo "$REPO"
fi
(cd probes && sha256sum -c LOWP_INPUT_SHA256SUMS.txt > ../lowP_addon/input_verification.log)
# Do not resubmit any previously run low-P case.
for p in 03 05 06 08 10; do
  c="probes/P${p}_extension"
  [[ ! -e "$c/.nek_uniformmesh" && ! -e "$c/nek5000" ]] || { echo "Existing run: $c"; exit 1; }
done
# Queue after active original Stage002 jobs, preserving max five concurrent probes.
squeue -h -u "$USER" -o '%i|%Z' > lowP_addon/queue_before_submit.txt
ids=$("$PYTHON_BIN" - <<'PY'
from pathlib import Path
import re
root=Path.cwd()/'probes'
old={str((root/x).resolve()) for x in ('P12_rigid','P12_extension','P16_rigid','P16_extension')}
ids=set()
for line in Path('lowP_addon/queue_before_submit.txt').read_text().splitlines():
    job,sep,wd=line.partition('|')
    if not sep: continue
    wd=wd.strip(); job=job.strip()
    if wd in old:
        if not re.fullmatch(r'\d+(?:_\d+)?',job): raise SystemExit('Unrecognized active original job ID: '+job)
        ids.add(job)
    if wd in {str(root/f'P{p:02d}_extension') for p in (3,5,6,8,10)}: raise SystemExit('Active low-P job already exists')
print(':'.join(sorted(ids)))
PY
)
dep=()
if [[ -n "$ids" ]]; then dep=("--dependency=afterany:$ids"); echo "Waiting for existing Stage002 jobs: $ids"; fi
mkdir -p lowP_addon/slurm
job=$(sbatch --parsable "${dep[@]}" --export=ALL --output="$PWD/lowP_addon/slurm/%A_%a.log" --error="$PWD/lowP_addon/slurm/%A_%a.err" lowP_addon/lowP_array.slurm)
printf '%s\n' "$job" > probes/LOWP_JOB_ID.txt
echo "Low-P array submitted: $job (P3, P5, P6, P8, P10; 32 ranks each)"
