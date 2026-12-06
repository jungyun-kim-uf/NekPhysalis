#!/bin/bash
#SBATCH --job-name=physalisP08fast
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=4-00:00:00
#SBATCH --output=full_p8_%j.out
#SBATCH --error=full_p8_%j.err
set -euo pipefail
SECONDS=0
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
mkdir "$out/benchmark"
out=$(realpath "$out")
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
run_case() {
 local mode="$1" dest="$2" prefix="$3" start="$4" end="$5"
 mkdir "$dest" || return 1
 export PHYSALIS_PERF_MODE="$mode"
 runmpi ./full_p8_mpi "$GATE_DIR/mpi_fixture.bin" "$GATE_DIR/pre_compact.bin" \
 "$GATE_DIR/history_exterior.bin" "$dest/s32" 1e-10 "$GATE_DIR/patch_history.bin" \
 "$end" 20 "$ST/initial_s32.bin" "$prefix" "$start" "$ST/exact_monitor.bin" increment \
 "$ST/graddiv.bin" 4 "$ST/factor4.bin" 2>&1 | tee "$dest/trajectory.log" || return 1
 grep -qx STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS "$dest/trajectory.log" || return 1
 python3 audit_mpi_gate.py "$dest" "$((end-2))" "$((end-1))" "$end" || return 1
 touch "$dest/RUN_OK"
}
n="${BENCH_STEPS:-12}"
[[ "$n" =~ ^[0-9]+$ ]] && ((n>=6 && n<=50))
end=$((START_STEP+n))
((end<40000))
for mode in legacy exact triangular; do
 if run_case "$mode" "$out/benchmark/$mode" "$CHECKPOINT_DIR/s32" "$START_STEP" "$end"; then
  echo "BENCHMARK_MODE_PASS $mode"
 else
  echo "BENCHMARK_MODE_REJECT $mode"
  if [[ "$mode" == legacy ]]; then
   echo 'Legacy reference failed; do not proceed.' >&2
   exit 1
  fi
 fi
done
if python3 select_candidate.py "$out/benchmark" --start "$START_STEP" --end "$end" --elapsed "$SECONDS" --min-speedup 1.10; then
 mode=$(cat "$out/benchmark/selected_mode.txt")
else
 echo 'PERFORMANCE_OR_REGRESSION_GATE_BLOCKED_FULL_RUN'
 # Explicitly record research failure; no false FULL pass.
 exit 2
fi
if [[ "${BENCH_ONLY:-0}" == 1 ]]; then
 echo "BENCHMARK_ONLY_USER_REQUESTED $mode"
 exit 0
fi
run_case "$mode" "$out/full" "$out/benchmark/$mode/s32" "$end" 40000
echo ALL_P8_FULL_CONTINUATION_GATES_PASS_40000
