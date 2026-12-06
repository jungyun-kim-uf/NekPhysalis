#!/usr/bin/env bash
set -euo pipefail
[[ $# -ge 2 && $# -le 3 ]] || { echo "Usage: $0 BASE_9R NEW_ROOT [1000|40000]" >&2; exit 2; }
here="$(cd "$(dirname "$0")" && pwd -P)"
base="$(realpath "$1")"; dest="$(realpath -m "$2")"; steps="${3:-1000}"
python3 -c 'import numpy,scipy'
python3 "$here/prepare_M.py" --previous "$base" --out "$dest" --steps "$steps"
# Five independent jobs, no arrays or data dependencies.
# Refuse to submit if the root is not newly prepared. Save each accepted ID
# immediately; if submission fails, the already submitted IDs stay recorded.
for name in M0_CONTROL M2_PAIRED_GRAD M3_IMPLICIT_VISC M4_HELMHOLTZ_PRED M5_ANALYTIC_DEFECT; do
    jid="$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION \
      -u SBATCH_DEPENDENCY -u SBATCH_ARRAY_INX -u SBATCH_NTASKS \
      -u SBATCH_NTASKS_PER_NODE -u SBATCH_CPUS_PER_TASK -u SBATCH_NODES \
      sbatch --parsable --chdir="$dest/$name" \
      --nodes=1 --ntasks=32 --ntasks-per-node=32 --cpus-per-task=1 \
      "$dest/$name/set.slurm")"
    printf '%s\t%s\n' "$name" "$jid" | tee -a "$dest/jobs.txt"
done
