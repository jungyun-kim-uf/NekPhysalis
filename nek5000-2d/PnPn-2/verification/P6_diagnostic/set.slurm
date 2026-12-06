#!/usr/bin/env bash
#SBATCH --job-name=U20_P06_Q6D_8
#SBATCH --account=ccmt
#SBATCH --qos=ccmt
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --time=24:00:00
#SBATCH --output=Q6_diag_%j.out
#SBATCH --error=Q6_diag_%j.err

set -euo pipefail
fail(){ echo "FATAL Q6D: $*" >&2; exit 2; }
case_dir="${SLURM_SUBMIT_DIR:-$(pwd)}"
case_dir="$(cd "$case_dir" && pwd)"
[[ -f "$case_dir/README_Q6_Diagnostic.md" ]] || {
  echo "Run cd <diagnostic_case> before sbatch set.slurm" >&2
  exit 2
}
cd "$case_dir"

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

# Safety: this is a fresh, isolated case. Refuse to erase any previous run.
if compgen -G "set0.f?????" >/dev/null || compgen -G "Q6diag_*_rank????.csv" >/dev/null || [[ -e ./nek5000 ]]; then
  fail "run outputs already exist; use a freshly unpacked diagnostic case"
fi
[[ -d ACTIVE_CORE_BK/core ]] || fail "bundled NekPhysalis core missing"
grep -Eq '^[[:space:]]*parameter[[:space:]]*\(lpmin=8\)' SIZE || fail "SIZE lpmin not 8"
grep -Eq '^numSteps[[:space:]]*=[[:space:]]*40000' set.par || fail "unexpected time horizon"
bash ./prepare_mesh.sh
NEK_BASE="${NEK_BASE:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}"
[[ -x "$NEK_BASE/bin/makenek" ]] || fail "missing Nek5000 bin/makenek at NEK_BASE=$NEK_BASE"
PRIVATE_NEK="$case_dir/.nek_uniformmesh"
[[ ! -e "$PRIVATE_NEK" ]] || fail "private build tree exists; fresh run required"
mkdir -p "$PRIVATE_NEK"
for item in "$NEK_BASE"/*; do
  b="$(basename "$item")"
  [[ "$b" == "run" || "$b" == "core" ]] && continue
  ln -s "$item" "$PRIVATE_NEK/$b"
done
cp -a "$case_dir/ACTIVE_CORE_BK/core" "$PRIVATE_NEK/core"
export NEK_SOURCE_ROOT="$PRIVATE_NEK"
mkdir -p obj
printf 'set\n%s/\n' "$case_dir" > SESSION.NAME

echo "Q6D: cold start P6, 8 MPI, steps=40000, dt=2e-5"
echo N | bash ./makenek set
[[ -x ./nek5000 ]] || fail "Nek5000 build failed"
if srun --mpi=list 2>&1 | grep -q pmix_v4; then
  srun --mpi=pmix_v4 -n 8 ./nek5000
elif srun --mpi=list 2>&1 | grep -q pmix; then
  srun --mpi=pmix -n 8 ./nek5000
else
  mpiexec -np 8 ./nek5000
fi

test -f drag.dat || fail "missing drag.dat"
test -f stage37_convergence_history.dat || fail "missing stage37 convergence"
test -f stage27_postsolve_diag.dat || fail "missing stage27 pressure"
test -f stage38_rings_r1050_t040000.dat || {
  echo "NOTE: expected last ring filename differs; checking generic stage38 rings"
  compgen -G "stage38_rings_r*_t*.dat" >/dev/null || fail "missing stage38 rings"
}
compgen -G "set0.f?????" >/dev/null || fail "no field output"
nvel="$(find . -maxdepth 1 -type f -name 'Q6diag_vel_rank????.csv' | wc -l)"
npres="$(find . -maxdepth 1 -type f -name 'Q6diag_pressure_rank????.csv' | wc -l)"
echo "Q6D: velocity rank files=$nvel /8, pressure rank files=$npres /8"
[[ "$nvel" -eq 8 && "$npres" -eq 8 ]] || fail "missing rank diagnostic files"
python3 ./postprocess_Q6_diag.py --root . || {
   echo "WARNING: simulation succeeded but Python postprocess failed" >&2
   exit 3
}
echo "Q6D: full cold-start run and analysis completed"
