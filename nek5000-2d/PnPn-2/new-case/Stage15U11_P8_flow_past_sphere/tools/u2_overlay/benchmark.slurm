#!/bin/bash
#SBATCH --job-name=physalisU2bench
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --output=u2_%j.out
#SBATCH --error=u2_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
: "${ST:?}" "${GATE_DIR:?}" "${GS_LIB:?}" "${CHECKPOINT_DIR:?}" "${START_STEP:?}"
[[ "${SLURM_NTASKS:?}" == 32 ]]
sha256sum -c SHA256SUMS.txt
(cd "$ST" && sha256sum -c data_SHA256.txt)
(cd "$GATE_DIR" && sha256sum -c "$ST/fixture_SHA256.txt")
python3 audit_mpi_gate.py "$CHECKPOINT_DIR" "$((START_STEP-2))" "$((START_STEP-1))" "$START_STEP"
module purge
module load ufrc || true
module load gcc/14.2 || module load gcc/14.2.0
module load openmpi/5.0.10
module list
export FC=mpifort CC=mpicc OMPI_MCA_coll_hcoll_enable=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PHYSALIS_PERF_MODE=triangular
unset PHYSALIS_U1_MODE
bash build_mpi.sh 2>&1 | tee "build_${SLURM_JOB_ID}.log"
out=$(pwd -P)/results_u2_${SLURM_JOB_ID}
mkdir "$out"
(lscpu; hostname; scontrol show job "$SLURM_JOB_ID"; mpifort --version; mpiexec --version) > "$out/environment.txt" 2>&1 || true
n=${BENCH_STEPS:-32}; [[ "$n" =~ ^[0-9]+$ ]] && ((n>=24 && n<=100))
end=$((START_STEP+n)); ((end<40000))
printf '%s %s\n' "$START_STEP" "$end" > "$out/window.txt"
mpi_list="$(srun --mpi=list 2>&1 || true)"
runmpi() {
 if grep -q pmix_v4 <<< "$mpi_list"; then srun --mpi=pmix_v4 -n 32 "$@"
 elif grep -q pmix <<< "$mpi_list"; then srun --mpi=pmix -n 32 "$@"
 else mpiexec -np 32 "$@"; fi
}
for mode in reference kernels cycle local local_predict; do
 dest="$out/$mode"; mkdir "$dest"
 export PHYSALIS_U2_MODE="$mode"
 if runmpi ./full_p8_mpi "$GATE_DIR/mpi_fixture.bin" "$GATE_DIR/pre_compact.bin" \
 "$GATE_DIR/history_exterior.bin" "$dest/s32" 1e-10 "$GATE_DIR/patch_history.bin" \
 "$end" 20 "$ST/initial_s32.bin" "$CHECKPOINT_DIR/s32" "$START_STEP" "$ST/exact_monitor.bin" increment \
 "$ST/graddiv.bin" 4 "$ST/factor4.bin" 2>&1 | tee "$dest/trajectory.log" && \
 grep -qx STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS "$dest/trajectory.log" && \
 python3 audit_mpi_gate.py "$dest" "$((end-2))" "$((end-1))" "$end"; then
  touch "$dest/RUN_OK"
 else
  echo "REJECT $mode"
  if [[ "$mode" == reference ]]; then exit 1; fi
 fi
done
python3 analyze_u2.py "$out"
# Research benchmark only. Never automatically promote candidate to a full run.
