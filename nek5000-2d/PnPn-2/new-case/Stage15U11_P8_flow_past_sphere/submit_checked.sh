#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SOURCE_SHA256SUMS.txt >/dev/null
# Previous U9 submission may have exported the original step-1000 checkpoint.
# U11 accepts only the actual U10R Job 54527849 checkpoint.
if [[ -n ${U11_CHECKPOINT_DIR:-} ]]; then
 export CHECKPOINT_DIR="$U11_CHECKPOINT_DIR"
else
 unset CHECKPOINT_DIR
fi
source tools/check_inputs.sh
[[ ! -e build_pass.txt && ! -e .nek_uniformmesh ]] || { echo 'FATAL: fresh U11 case required; preserve existing results.' >&2; exit 2; }
# Explicit exports are rechecked on compute node; no path substitution there.
sbatch --export=ALL "$@" set.slurm
