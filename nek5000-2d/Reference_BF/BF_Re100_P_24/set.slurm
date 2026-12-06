#!/bin/bash
#SBATCH --job-name=polR100P24
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --time=14:00:00
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err

set -euo pipefail

# Report convergence case: polynomial_order_convergence, Re=100, level=P24.
#   * common S4: x/a=[-72,88], r/a=[0,40]
#   * isolated fixed sphere; Uinf set per Re, viscosity fixed in set.par
#   * BCs: upstream v, outer radial v, outlet O, axis A, sphere W
#   * original/unmodified Nek5000 core
#   * target Re set by prescribed Uinf with fixed viscosity
fatal() { echo "FATAL: $*" >&2; exit 2; }

if command -v module >/dev/null 2>&1; then
  module purge || true
  module load ufrc gcc/14.2.0 openmpi/5.0.10
  echo "ACTIVE_MODULES_BEGIN"
  module list 2>&1 || true
  echo "ACTIVE_MODULES_END"
fi
export OMPI_MCA_coll_hcoll_enable=0

if command -v mpifort >/dev/null 2>&1; then
  export FC="mpifort -mcmodel=large"
  export LD="mpifort -mcmodel=large"
elif command -v mpif90 >/dev/null 2>&1; then
  export FC="mpif90 -mcmodel=large"
  export LD="mpif90 -mcmodel=large"
elif command -v mpif77 >/dev/null 2>&1; then
  export FC="mpif77 -mcmodel=large"
  export LD="mpif77 -mcmodel=large"
else
  fatal "no MPI Fortran wrapper found after module load"
fi
export CC="${CC:-mpicc}"
echo "ACTIVE_BUILD_WRAPPERS FC=${FC} LD=${LD} CC=${CC}"

case_dir="${SLURM_SUBMIT_DIR:-$(pwd)}"
case_dir="$(cd "${case_dir}" && pwd)"
cd "${case_dir}"

for f in set.usr SIZE set.box set.par makenek generate_set_re2.py; do
  [[ -f "${f}" ]] || fatal "missing ${case_dir}/${f}"
done
chmod +x makenek generate_set_re2.py 2>/dev/null || true

if [[ -n "${NEK_SOURCE_ROOT:-}" && \
      ! -f "${NEK_SOURCE_ROOT}/core/drive2.f" ]]; then
  echo "WARNING: ignoring invalid NEK_SOURCE_ROOT=${NEK_SOURCE_ROOT}" >&2
  unset NEK_SOURCE_ROOT
fi

if [[ -z "${NEK_SOURCE_ROOT:-}" ]]; then
  if [[ -n "${NEKROOT:-}" && -f "${NEKROOT}/core/drive2.f" ]]; then
    export NEK_SOURCE_ROOT="${NEKROOT}"
  else
    search_dir="${case_dir}"
    while [[ "${search_dir}" != "/" ]]; do
      if [[ -d "${search_dir}/core" && \
            -f "${search_dir}/core/drive2.f" ]]; then
        export NEK_SOURCE_ROOT="${search_dir}"
        break
      fi
      search_dir="$(dirname "${search_dir}")"
    done
  fi
fi
: "${NEK_SOURCE_ROOT:?Set NEK_SOURCE_ROOT or NEKROOT before submit.}"
core="${NEK_SOURCE_ROOT}/core/drive2.f"
[[ -f "${core}" ]] || fatal "Missing ${core}"

echo "NEK_SOURCE_ROOT=${NEK_SOURCE_ROOT}"
echo "Using unmodified original Nek5000 core (no Physalis)."
echo "CASE_VERSION=BF_P_REFERENCE_UPDATED_DT_RE100_P24_V1"

find "${NEK_SOURCE_ROOT}/bin" "${NEK_SOURCE_ROOT}/core" \
     "${NEK_SOURCE_ROOT}/tools" "${NEK_SOURCE_ROOT}/3rd_party" \
     -type f -exec chmod +x {} + 2>/dev/null || true
chmod +x ./makenek 2>/dev/null || true

# Custom generator writes the verified S4 body-fitted mesh; then genmap is used.
if [[ ! -x "${NEK_SOURCE_ROOT}/bin/genmap" ]]; then
  tool_lock="${NEK_SOURCE_ROOT}/.bf_genmap_build.lock"
  if command -v flock >/dev/null 2>&1; then
    (
      flock -x 9
      if [[ ! -x "${NEK_SOURCE_ROOT}/bin/genmap" ]]; then
        echo "genmap not found -- building once under lock"
        ( cd "${NEK_SOURCE_ROOT}/tools" && ./maketools genmap )
      fi
    ) 9>"${tool_lock}"
  else
    ( cd "${NEK_SOURCE_ROOT}/tools" && ./maketools genmap )
  fi
  [[ -x "${NEK_SOURCE_ROOT}/bin/genmap" ]] || \
    fatal "maketools did not produce bin/genmap"
fi

find_nek_tool() {
  local name="$1" candidate
  for candidate in \
    "${NEK_SOURCE_ROOT}/bin/${name}" \
    "${NEK_SOURCE_ROOT}/tools/${name}/${name}"; do
    [[ -x "${candidate}" ]] && { echo "${candidate}"; return 0; }
  done
  command -v "${name}" 2>/dev/null || true
}

genmap="$(find_nek_tool genmap)"
[[ -x "${genmap}" ]] || fatal "genmap not found"
command -v python3 >/dev/null 2>&1 || fatal "python3 not found"

rm -f "drag.dat"

rm -f set.re2 set.ma2 set.map SESSION.NAME
python3 ./generate_set_re2.py
[[ -f set.re2 ]] || fatal "local-O/cart generator did not produce set.re2"
printf 'set\n\n' | "${genmap}"
[[ -f set.ma2 || -f set.map ]] || fatal "genmap failed"
printf 'set\n%s/\n' "${case_dir}" > SESSION.NAME

echo "ACTIVE_SESSION_NAME_BEGIN"
sed -n '1,2p' SESSION.NAME
echo "ACTIVE_SESSION_NAME_END"

# Serialize ONLY the shared Nek5000 dependency build.  The case builds and
# simulations remain fully parallel.  This avoids concurrent -build-dep races
# in NEK_SOURCE_ROOT/3rd_party when many jobs start simultaneously.
dep_lock="${NEK_SOURCE_ROOT}/.bf_nek_builddep.lock"
if command -v flock >/dev/null 2>&1; then
  (
    flock -x 9
    echo "Checking/building shared Nek5000 dependencies under lock..."
    "${NEK_SOURCE_ROOT}/bin/nekconfig" -build-dep
  ) 9>"${dep_lock}"
else
  echo "WARNING: flock unavailable; running dependency check without lock."
  "${NEK_SOURCE_ROOT}/bin/nekconfig" -build-dep
fi
export NEK_SKIP_BUILD_DEP=1


rm -rf obj nek5000 set.f makefile .makefile .state compiler.out build.log
mkdir -p obj
echo N | bash ./makenek set
[[ -x ./nek5000 ]] || fatal "Build did not produce ${case_dir}/nek5000"

ntasks="${SLURM_NTASKS:-${NTASKS:-32}}"
echo "Starting run in ${case_dir} with ntasks=${ntasks}"

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  if [[ -n "${HPC_PMIX:-}" ]]; then
    exec srun --mpi="${HPC_PMIX}" -n "${ntasks}" ./nek5000
  elif srun --mpi=list 2>&1 | grep -q 'pmix_v4'; then
    exec srun --mpi=pmix_v4 -n "${ntasks}" ./nek5000
  elif srun --mpi=list 2>&1 | grep -q 'pmix'; then
    exec srun --mpi=pmix -n "${ntasks}" ./nek5000
  else
    exec srun -n "${ntasks}" ./nek5000
  fi
elif command -v mpiexec >/dev/null 2>&1; then
  exec mpiexec -np "${ntasks}" ./nek5000
else
  fatal "Neither srun nor mpiexec found"
fi
