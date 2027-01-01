#!/bin/bash
#SBATCH --job-name=TD05_D2
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=06:00:00
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err
set -euo pipefail
fatal(){ echo "FATAL: $*" >&2; exit 2; }
case_dir="$(cd "${NP_CASE_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}" && pwd)"
pkg_dir="$(cd "$case_dir/.." && pwd)"
cd "$case_dir"
[[ "${SLURM_NTASKS:-0}" == 32 ]] || fatal '32 MPI ranks required'
[[ -f "$pkg_dir/PREPARED.json" && -f INPUT_SHA256SUMS.txt ]] || fatal 'Incomplete standalone A04 package'
sha256sum -c INPUT_SHA256SUMS.txt
printf '%s  %s\n' '6260f7d37581571da688c9f2c2d5d2b39896f302c9a8cc1c383b194a9b3b37b9' "$pkg_dir/ACTIVE_CORE_BK/SHA256SUMS.txt" | sha256sum -c -
(cd "$pkg_dir/ACTIVE_CORE_BK" && sha256sum -c SHA256SUMS.txt)
[[ ! -e RUN_STARTED && ! -e RUN_COMPLETE.json ]] || fatal 'Existing run: use a fresh case copy'
if compgen -G 'set0.f*' >/dev/null; then fatal 'Existing field files'; fi
# Atomic run lock; also prevents concurrent duplicate submissions.
(set -o noclobber; printf '%s\n' "${SLURM_JOB_ID:-unknown}" > RUN_STARTED) || fatal 'Case already started'
if command -v module >/dev/null 2>&1; then
  module purge || true
  module load ufrc || true
  module load gcc/14.2 2>/dev/null || module load gcc/14.2.0
  module load openmpi/5.0.10
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_coll_hcoll_enable=0
export FC='mpifort -mcmodel=large' LD='mpifort -mcmodel=large' CC=mpicc
export FFLAGS='-fallow-argument-mismatch -std=legacy -w'
NEK_BASE="${NEK_BASE:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}"
export NEK_BASE
PRIVATE_NEK="$case_dir/.nek_uniformmesh"
[[ -d "$NEK_BASE" && -x "$NEK_BASE/bin/makenek" ]] || fatal 'NEK_BASE invalid'
[[ ! -e "$PRIVATE_NEK" ]] || fatal 'Private core already exists'
bash ./prepare_mesh.sh
mkdir -p "$PRIVATE_NEK"
for item in "$NEK_BASE"/*; do
  b="$(basename "$item")"
  [[ "$b" == run || "$b" == core ]] && continue
  if [[ "$b" == 3rd_party ]]; then
    cp -aL "$item" "$PRIVATE_NEK/$b"
  else
    ln -s "$item" "$PRIVATE_NEK/$b"
  fi
done
cp -a "$pkg_dir/ACTIVE_CORE_BK/core" "$PRIVATE_NEK/core"
export NEK_SOURCE_ROOT="$PRIVATE_NEK"
mkdir -p obj
printf 'set\n%s/\n' "$case_dir" > SESSION.NAME
# Preserve U20 compiler and startup mechanism.
echo N | bash ./makenek set
[[ -x ./nek5000 ]] || fatal 'build failed'
mpi_types="$(srun --mpi=list 2>&1 || true)"
if grep -q pmix_v4 <<< "$mpi_types"; then
  srun --mpi=pmix_v4 -n 32 ./nek5000
elif grep -q pmix <<< "$mpi_types"; then
  srun --mpi=pmix -n 32 ./nek5000
else
  mpiexec -np 32 ./nek5000
fi
python3 "$pkg_dir/verify_run.py" "$case_dir"
