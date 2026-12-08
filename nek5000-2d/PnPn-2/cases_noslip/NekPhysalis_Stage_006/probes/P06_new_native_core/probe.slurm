#!/bin/bash
#SBATCH --job-name=NP004_probe
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --time=08:00:00
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
case_dir=$PWD
EXPECTED_RANKS=32
[[ ${SLURM_NTASKS:?} == "$EXPECTED_RANKS" ]] || exit 3
pkg_dir=$(cd ../.. && pwd)
: "${NEK_BASE:?Set NEK_BASE to actual Nek5000_physalis_2d root}"
: "${PYTHON_BIN:?Set PYTHON_BIN to active plot environment Python}"
if command -v module >/dev/null 2>&1; then
  module purge || true
  module load ufrc || true
  module load gcc/14.2 2>/dev/null || module load gcc/14.2.0
  module load openmpi/5.0.10
fi
export OMPI_MCA_coll_hcoll_enable=0
export FC='mpifort -mcmodel=large' LD='mpifort -mcmodel=large' CC=mpicc
export FFLAGS='-fallow-argument-mismatch -std=legacy -w'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Preserve fixed source and mesh; no prepare_mesh regeneration required.
if compgen -G 'set0.f?????' >/dev/null || [[ -e .nek_uniformmesh || -e nek5000 ]]; then echo 'Refusing existing run'; exit 1; fi
mkdir .nek_uniformmesh
for item in "$NEK_BASE"/*; do
  b=$(basename "$item"); [[ "$b" == run || "$b" == core ]] && continue
  ln -s "$item" ".nek_uniformmesh/$b"
done
cp -a ../ACTIVE_CORE_BK/core .nek_uniformmesh/core
export NEK_SOURCE_ROOT="$case_dir/.nek_uniformmesh"
printf 'set\n%s/\n' "$case_dir" > SESSION.NAME
mkdir -p obj
# Original U20 compiler/build route.
build_rc=0
echo N | bash ./makenek set >build.log 2>&1 || build_rc=$?
if (( build_rc == 0 )) && [[ ! -x ./nek5000 ]]; then build_rc=2; fi
printf '%s\n' "$build_rc" > build_exit_code.txt
if (( build_rc != 0 )); then
  echo "NP006 build failed (exit $build_rc); CFD not started" >&2
  exit "$build_rc"
fi
sha256sum nek5000 set.usr SIZE STAGE12 set.par set.re2 set.ma2 .nek_uniformmesh/core/induct.f .nek_uniformmesh/core/planx.f > executed.sha256
rc=0
if srun --mpi=list 2>&1 | grep -q pmix_v4; then
  srun --mpi=pmix_v4 -n 32 ./nek5000 || rc=$?
elif srun --mpi=list 2>&1 | grep -q pmix; then
  srun --mpi=pmix -n 32 ./nek5000 || rc=$?
else
  mpiexec -np 32 ./nek5000 || rc=$?
fi
printf '%s\n' "$rc" > solver_exit_code.txt
feedback=0
"$PYTHON_BIN" "$pkg_dir/feedback_audit.py" --case "$case_dir" >feedback_audit.log 2>&1 || feedback=$?
printf '%s\n' "$feedback" > feedback_exit_code.txt
post=0
"$PYTHON_BIN" "$pkg_dir/probe_postprocess.py" --case "$case_dir" --baseline-module "$pkg_dir/verified_baseline.py" >postprocess.log 2>&1 || post=$?
printf '%s\n' "$post" > postprocess_exit_code.txt
(( rc == 0 && feedback == 0 && post == 0 ))
