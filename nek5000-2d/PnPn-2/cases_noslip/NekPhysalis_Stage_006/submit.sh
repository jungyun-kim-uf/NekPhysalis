#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export REPO=${REPO:-/home/jungyun.kim/NekPhysalis_GitHub}
export NEK_BASE=${NEK_BASE:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}
export U20_ROOT=${U20_ROOT:-$NEK_BASE/run/2d-pnpn2-baseline/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED}
CORE=${CORE:-$U20_ROOT/P12_U6400_HN3_GL048_S1S1_Q1140_64MPI/.nek_uniformmesh/core}
export PYTHON_BIN=$(command -v python)
"$PYTHON_BIN" -c 'import numpy,scipy,pandas,pymech'
"$PYTHON_BIN" prepare.py --repo "$REPO" --core "$CORE"
(cd probes; sha256sum -c INPUT_SHA256SUMS.txt > ../input_verification.log)
for c in probes/P05_rigid_native_core probes/P06_new_native_core probes/P08_new_native_core probes/P12_extension_native_control probes/P12_extension_native_core; do
  id=$(cd "$c"; env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch --parsable --export=ALL probe.slurm)
  printf '%s %s\n' "$c" "$id" | tee -a jobs.txt
done
