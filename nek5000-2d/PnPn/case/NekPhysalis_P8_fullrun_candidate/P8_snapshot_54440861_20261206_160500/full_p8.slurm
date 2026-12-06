#!/bin/bash
#SBATCH --job-name=physalisP08full
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=4-00:00:00
#SBATCH --output=full_p8_%j.out
#SBATCH --error=full_p8_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
: "${ST:?}" "${GATE_DIR:?}" "${GS_LIB:?}" "${CHECKPOINT_DIR:?}" "${START_STEP:?}"
[[ "${SLURM_NTASKS:?}" == 32 ]]
sha256sum -c SHA256SUMS.txt
(cd "$ST" && sha256sum -c data_SHA256.txt)
(cd "$GATE_DIR" && sha256sum -c "$ST/fixture_SHA256.txt")
module purge
module load ufrc || true
module load gcc/14.2 || module load gcc/14.2.0
module load openmpi/5.0.10
module list
export FC=mpifort CC=mpicc OMPI_MCA_coll_hcoll_enable=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
bash build_mpi.sh 2>&1 | tee "build_${SLURM_JOB_ID}.log"
out="results_p8_${SLURM_JOB_ID}"
mkdir "$out"
mpi_list="$(srun --mpi=list 2>&1 || true)"
runmpi() {
 if grep -q pmix_v4 <<< "$mpi_list"; then
  srun --mpi=pmix_v4 -n 32 "$@"
 elif grep -q pmix <<< "$mpi_list"; then
  srun --mpi=pmix -n 32 "$@"
 else
  mpiexec -np 32 "$@"
 fi
}
runmpi ./full_p8_mpi "$GATE_DIR/mpi_fixture.bin" "$GATE_DIR/pre_compact.bin" \
 "$GATE_DIR/history_exterior.bin" "$out/s32" 1e-10 "$GATE_DIR/patch_history.bin" \
 40000 20 "$ST/initial_s32.bin" "$CHECKPOINT_DIR/s32" "$START_STEP" "$ST/exact_monitor.bin" increment \
 "$ST/graddiv.bin" 4 "$ST/factor4.bin" 2>&1 | tee "$out/trajectory.log"
grep -qx STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS "$out/trajectory.log"
python3 audit_mpi_gate.py "$out" 39998 39999 40000
echo ALL_P8_FULL_CONTINUATION_GATES_PASS_40000
