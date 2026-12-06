#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
here=$(pwd -P)
NEK_ROOT="${NEK_ROOT:-/blue/bala1s/jungyun.kim/Nek5000_physalis_2d}"
BASE="${CASE_ROOT:-$NEK_ROOT/run/2d-pnpn2-stage1-Temporal_constraint_preservation}"
export ST="${ST:-$BASE/Stage15ST}"
export GATE_DIR="${GATE_DIR:-$BASE/Stage14Q_MPI_trajectory_gate}"
export GS_LIB="${GS_LIB:-$NEK_ROOT/3rd_party/gslib/lib/libgs.a}"
export CHECKPOINT_DIR="${1:-$ST/results_stage15u_54382981}"
export START_STEP="${2:-124}"
if ! [[ "$START_STEP" =~ ^[0-9]+$ ]] || (( START_STEP<124 || START_STEP>=40000 )); then
  echo "Invalid start step: $START_STEP" >&2; exit 1
fi
for d in "$ST" "$GATE_DIR" "$CHECKPOINT_DIR"; do
  test -d "$d" || { echo "MISSING DIRECTORY $d" >&2; exit 1; }
done
export ST="$(cd "$ST" && pwd -P)"
export GATE_DIR="$(cd "$GATE_DIR" && pwd -P)"
export CHECKPOINT_DIR="$(cd "$CHECKPOINT_DIR" && pwd -P)"
for f in "$GATE_DIR"/{mpi_fixture,pre_compact,history_exterior,patch_history}.bin "$ST"/{initial_s32,exact_monitor,graddiv,factor4}.bin "$GS_LIB"; do
  test -s "$f" || { echo "MISSING $f" >&2; exit 1; }
done
# The original Stage15 input manifests remain on HPC; none were in the source-only upload.
test -s "$ST/data_SHA256.txt"
test -s "$ST/fixture_SHA256.txt"
(cd "$ST" && sha256sum -c data_SHA256.txt)
(cd "$GATE_DIR" && sha256sum -c "$ST/fixture_SHA256.txt")
sha256sum -c SHA256SUMS.txt
python3 audit_mpi_gate.py "$CHECKPOINT_DIR" "$((START_STEP-2))" "$((START_STEP-1))" "$START_STEP"
nm -g "$GS_LIB" > gslib_symbols.txt
grep -Eq ' [Tt] fgslib_gs_setup_($|[[:space:]])' gslib_symbols.txt
grep -Eq ' [Tt] fgslib_gs_op_($|[[:space:]])' gslib_symbols.txt
# Do not duplicate submissions for this package unless previous job was reviewed.
if [[ -e submitted_job.txt ]]; then
 echo 'Existing submitted_job.txt; inspect previous job before manually moving the record.' >&2; exit 1
fi
while IFS= read -r name; do [[ -z "$name" ]] || unset "$name"; done < <(compgen -e | grep '^SBATCH_' || true)
args=()
if [[ -n "${SLURM_ACCOUNT:-}" ]]; then args+=(--account="$SLURM_ACCOUNT"); fi
job=$(sbatch --parsable --time=4-00:00:00 --export=ALL "${args[@]}" full_p8.slurm)
printf '%s\n' "$job" | tee submitted_job.txt
