#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
SOLVER="${NEKRS_PHYSALIS_CORE_HOME:?Set NEKRS_PHYSALIS_CORE_HOME to patched solver installation}"
[[ -x "$SOLVER/bin/nekrs" && -f "$SOLVER/.physalis_stage5c_h2_dynamic_core" ]] || { echo 'Missing validated Physalis patched nekRS install' >&2; exit 10; }
python3 "$ROOT/verify.py"
TOKENS=(Re0001 Re0010 Re0100 Re0500 Re1000)
case_dir() { printf '%s/cases/Uout-S1__Pin-S1__%s_GL32x32' "$ROOT" "$1"; }
case "${1:---dry-run}" in
 --dry-run)
  for token in "${TOKENS[@]}"; do
   d="$(case_dir "$token")"
   [[ -f "$d/run_gpu.slurm" ]] || { echo "Missing: $d" >&2; exit 3; }
   echo "READY $token (2GPU 2MPI): $d"
  done
  echo 'Independent jobs: 5 x 2 GPUs. With 6 available GPUs at most 3 can run concurrently; no dependencies.'
  echo 'WARNING Re1000 dt=0.0002 NOT verified stable; earlier dt=0.0004 diverged. Consider isolated run before full launch.'
 ;;
 --submit)
  [[ ! -e "$ROOT/submitted_jobs.tsv" ]] || { echo 'submitted_jobs.tsv exists; refusing duplicate submission' >&2; exit 2; }
  printf 'case\tjob_id\tgpus\n' > "$ROOT/submitted_jobs.tsv"
  for token in "${TOKENS[@]}"; do
   d="$(case_dir "$token")"
   [[ -f "$d/run_gpu.slurm" && -f "$d/np3d.par" ]] || { echo "Missing: $d" >&2; exit 3; }
   jid="$(sbatch --parsable "--chdir=$d" "--export=ALL,NEKRS_PHYSALIS_CORE_HOME=$SOLVER" "$d/run_gpu.slurm")"
   jid="${jid%%;*}"
   printf '%s\t%s\t2\n' "$token" "$jid" >> "$ROOT/submitted_jobs.tsv"
   echo "SUBMITTED $token job=$jid gpus=2"
  done
 ;;
 *) echo 'Usage: bash submit.sh --dry-run | --submit' >&2; exit 2 ;;
esac
