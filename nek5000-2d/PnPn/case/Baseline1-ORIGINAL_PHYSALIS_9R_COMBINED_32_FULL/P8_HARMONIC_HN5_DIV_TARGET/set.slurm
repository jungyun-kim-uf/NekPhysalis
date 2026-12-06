#!/usr/bin/env bash
#SBATCH --job-name=SN9R_COMBINED
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=1-12:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
fail() { echo "FATAL QH: $*" >&2; exit 2; }
test -s QH_READY && test -s ../QH_PAIR_READY || fail "paired prepare incomplete"
[[ "${SLURM_NTASKS:-0}" == "32" ]] || fail "requires exactly 32 MPI tasks"
printf '%s  %s\n' "$(cat ../QH_PAIR_READY)" "../QH_PAIR.json" | sha256sum -c -
if [[ -e .nek_qh || -e nek5000 || -e ne_coeff_history.dat || -e QH_COMPLETE ]]; then
    fail "not a fresh case; create a new output directory"
fi
test ! -e STAGE35AD_RESTART_ON || fail "restart marker forbidden"
test ! -e audit_snapshot.fld || fail "frozen restart not permitted"
grep -Eq '^numSteps[[:space:]]*=[[:space:]]*40000[[:space:]]*$' set.par || fail "wrong numSteps"
grep -Eq '^[[:space:]]*parameter[[:space:]]*\([[:space:]]*lpmin[[:space:]]*=[[:space:]]*32[[:space:]]*\)' SIZE || fail "lpmin mismatch"
sha256sum -c QH_INPUT_SHA256.txt > qh_input_check.log
if command -v module >/dev/null 2>&1; then
    module purge || true
    module load ufrc || true
    module load gcc/14.2 2>/dev/null || module load gcc/14.2.0
    module load openmpi/5.0.10
fi
export OMPI_MCA_coll_hcoll_enable=0
export FC="mpifort -mcmodel=large"
export LD="mpifort -mcmodel=large"
export CC="mpicc"
export FFLAGS="-fallow-argument-mismatch -std=legacy -w"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NEK_BASE="${NEK_BASE:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}"
[[ -x "$NEK_BASE/bin/makenek" ]] || fail "invalid NEK_BASE=$NEK_BASE"
case_dir="$(pwd)"
PRIVATE_NEK="$case_dir/.nek_qh"
mkdir -p "$PRIVATE_NEK"
for item in "$NEK_BASE"/*; do
    b="$(basename "$item")"
    [[ "$b" == "run" || "$b" == "core" ]] && continue
    ln -s "$item" "$PRIVATE_NEK/$b"
done
cp -a ACTIVE_CORE_BK/core "$PRIVATE_NEK/core"
export NEK_SOURCE_ROOT="$PRIVATE_NEK"
mkdir -p obj
printf 'set\n%s/\n' "$case_dir" > SESSION.NAME
echo "SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start, ranks=32"
( flock -x 9; echo N | bash ./makenek set ) 9>"$NEK_BASE/.nekphysalis_build.lock" 2>&1 | tee qh_build.log
[[ -x ./nek5000 ]] || fail "build failed"
mpi_list="$(srun --mpi=list 2>&1 || true)"
if grep -q pmix_v4 <<<"$mpi_list"; then
    srun --mpi=pmix_v4 -n 32 ./nek5000 2>&1 | tee qh_runtime.log
elif grep -q pmix <<<"$mpi_list"; then
    srun --mpi=pmix -n 32 ./nek5000 2>&1 | tee qh_runtime.log
else
    mpiexec -np 32 ./nek5000 2>&1 | tee qh_runtime.log
fi
grep -qi 'run successful: dying' qh_runtime.log || fail "Nek did not report normal termination"
grep -Eq 'Number of MPI ranks[[:space:]]*:[[:space:]]*32([[:space:]]|$)' qh_runtime.log || fail "runtime rank count mismatch"
test -s ne_coeff_history.dat || fail "missing live coefficient history"
test -s es_surface_history.dat || fail "missing live wall diagnostics"
test -s sm_pressure_history.dat || fail "missing true pressure residual"
test -s sm_pressure_cage_history.dat || fail "missing applied pressure cage check"
test -s sm_velocity_history.dat || fail "missing applied cage check"
test -s sm_core_history.dat || fail "missing core check"
test -s stage37_convergence_history.dat || fail "missing convergence history"
last_step=$(awk '!/^#/ && NF {s=$1} END {print s}' stage37_convergence_history.dat)
[[ "$last_step" == "40000" ]] || fail "incomplete full run"
printf '%s\n' '40000 32' > QH_COMPLETE
