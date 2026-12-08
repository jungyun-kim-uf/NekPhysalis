#!/bin/bash
#SBATCH --job-name=U15U11P08
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --ntasks-per-node=32
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.log
#SBATCH --error=slurm_%j.err
set -euo pipefail
fatal(){ echo "FATAL: $*" >&2; exit 2; }
cd "${SLURM_SUBMIT_DIR:?}"
case_dir=$(pwd -P)
[[ ${SLURM_NTASKS:?} == 32 ]] || fatal '32 MPI ranks required'
exec 9>.case.lock
flock -n 9 || fatal 'another job is using this case'
source tools/check_inputs.sh
module purge
module load ufrc || true
module load gcc/14.2 2>/dev/null || module load gcc/14.2.0
module load openmpi/5.0.10
module list
export OMPI_MCA_coll_hcoll_enable=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export FC=mpifort CC=mpicc
# Use actual user-uploaded native mesh and source. Do not rebuild a different geometry.
sha256sum -c SOURCE_SHA256SUMS.txt
(cd "$ST" && sha256sum -c data_SHA256.txt)
(cd "$GATE_DIR" && sha256sum -c "$ST/fixture_SHA256.txt")
# User edits to physical/frozen settings are rejected; only verified restart/benchmark window is editable.
python3 -c 'from tools.prepare_solver import config;config()'
[[ ${RUN_MODE:-benchmark} == benchmark ]] || fatal 'U11 fixed end-time validation only'
 [[ ! -e build_pass.txt && ! -e standalone_reference && ! -e .nek_uniformmesh ]] || fatal 'fresh case required for benchmark (do not delete previous results)'
 python3 tools/prepare_solver.py "$FAST_DIR"
 sha256sum -c HELPER_SHA256SUMS.txt
 read -r start end < window.txt
 CHECKPOINT_DIR=$(cat checkpoint_path.txt)
 python3 audit_mpi_gate.py "$CHECKPOINT_DIR" "$((start-2))" "$((start-1))" "$start"
 (cd "$CHECKPOINT_DIR" && sha256sum -c "$case_dir/tools/u10r_restart_SHA256SUMS.txt")
 # Use the native uploaded core, with private dependency copy for build isolation.
 mkdir .nek_uniformmesh
 for item in "$NEK_BASE"/*; do
  b=$(basename "$item"); [[ $b == run || $b == core ]] && continue
  if [[ $b == 3rd_party ]]; then cp -aL "$item" .nek_uniformmesh/3rd_party; else ln -s "$(realpath "$item")" ".nek_uniformmesh/$b"; fi
 done
 ln -s "$case_dir/core" .nek_uniformmesh/core
 # Normalize timestamps only in this private case, not in the original repository.
 find "$case_dir/core" -type f -exec touch {} +
 touch set.usr SIZE STAGE12
 export NEK_SOURCE_ROOT="$case_dir/.nek_uniformmesh"
 bash build_native_lib.sh 2>&1 | tee build_physalis.log
 export FC='mpifort -mcmodel=large' LD='mpifort -mcmodel=large'
 export FFLAGS='-fallow-argument-mismatch -std=legacy -w'
 export USR_LFLAGS="$case_dir/libphysalis_u2.a" USR=''
 printf 'set\n%s/\n' "$case_dir" > SESSION.NAME
 echo N | bash ./makenek set 2>&1 | tee build_native.log
 [[ -x ./nek5000 ]] || fatal 'native build failed'
 nm -g ./nek5000 > native_symbols.txt
 for s in nek_init_ gop_ u2_run_embedded_ u2_native_outpost_ outpost2_ crs_setup_ crs_solve_ crs_free_; do grep -Eq " [Tt] ${s}$" native_symbols.txt || fatal "missing symbol $s"; done
 unset USR_LFLAGS USR
 export FC=mpifort LD=mpifort
 sha256sum nek5000 libphysalis_u2.a > build_pass.txt
mpi_list=$(srun --mpi=list 2>&1 || true)
runmpi(){
 if grep -q pmix_v4 <<< "$mpi_list"; then srun --mpi=pmix_v4 -n 32 "$@"
 elif grep -q pmix <<< "$mpi_list"; then srun --mpi=pmix -n 32 "$@"
 else mpiexec -np 32 "$@"; fi
}
args_for(){
 local dest=$1
 ARGS=("$GATE_DIR/mpi_fixture.bin" "$GATE_DIR/pre_compact.bin" "$GATE_DIR/history_exterior.bin" "$dest/s32" 1e-10 "$GATE_DIR/patch_history.bin" "$end" 20 "$ST/initial_s32.bin" "$CHECKPOINT_DIR/s32" "$start" "$ST/exact_monitor.bin" increment "$ST/graddiv.bin" 4 "$ST/factor4.bin")
}
check_run(){
 local dest=$1
 grep -qx STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS "$dest/trajectory.log" && python3 audit_mpi_gate.py "$dest" "$((end-2))" "$((end-1))" "$end"
}
prepare_deck(){
 local dest=$1
 for f in set.re2 set.ma2 set.par surface_gl1024_mu.txt native_field_map.bin; do ln -s "$case_dir/$f" "$dest/$f"; done
 printf 'set\n%s/\n' "$dest" > "$dest/SESSION.NAME"
}
export PHYSALIS_PERF_MODE=triangular
unset PHYSALIS_U1_MODE
out="$case_dir/benchmark_${SLURM_JOB_ID}"; mkdir "$out" native_layout
cp window.txt "$out/"
(lscpu; hostname; scontrol show job "$SLURM_JOB_ID"; mpifort --version; mpiexec --version) > "$out/environment.txt" 2>&1 || true
export U2_NATIVE_LAYOUT=1
runmpi ./nek5000 2>&1 | tee "$out/native_layout.log"
grep -qx U2_NATIVE_LAYOUT_EXPORTED "$out/native_layout.log"
python3 tools/layout_audit.py native_layout "$GATE_DIR/mpi_fixture.bin" "$out"
cp "$out/native_field_map.bin" .
export U2_NATIVE_LAYOUT=0 PHYSALIS_U2_MODE=local_predict PHYSALIS_U3_MODE=cached
export PHYSALIS_U4_MODE=combined
export PHYSALIS_U5_MODE=project
export PHYSALIS_U6_MODE=history
export PHYSALIS_U7_MODE=xxt
dest="$out/compact"; mkdir "$dest"; prepare_deck "$dest"; args_for "$dest"
printf '%s\n' "${ARGS[@]}" > "$dest/u2_args.txt"
export PHYSALIS_U8_MODE=compact
(cd "$dest" && runmpi "$case_dir/nek5000") 2>&1 | tee "$dest/trajectory.log"
grep -qx U2_NATIVE_HOST_FINISHED "$dest/trajectory.log"
check_run "$dest"
for ((k=5000;k<40000;k+=1000)); do
 python3 audit_mpi_gate.py "$dest" "$((k-2))" "$((k-1))" "$k"
done
# Snapshot at restart is a diagnostic, not a newly advanced field.
python3 tools/verify_fields.py "$dest" "$out" 4000 10000 20000 30000 40000
python3 tools/accepted_history.py "$dest" "$dest"
python3 tools/strict_disk_u11.py "$GATE_DIR" "$CHECKPOINT_DIR" "$dest" "$out/strict_checkpoint_readback.json"
python3 tools/analyze_u11.py "$out"
# Hash all audited milestone triples only after the complete solver and diagnostic gates.
(cd "$dest" && sha256sum s32.step*.rank*.bin > CHECKPOINT_SHA256SUMS.txt)
sha256sum -c SOURCE_SHA256SUMS.txt
sha256sum -c HELPER_SHA256SUMS.txt
touch "$dest/RUN_OK"
echo "U11 END-TIME VALIDATION FINISHED: see $out/u11_report.json (not a native PNPN production promotion)"
