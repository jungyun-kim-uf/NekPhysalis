#!/bin/bash
set -euo pipefail
[[ $# -ge 2 && $# -le 3 ]] || { echo "usage: $0 BASE NEW_OUT [bounded|full|prototype]"; exit 2; }
pkg=$(cd "$(dirname "$0")" && pwd)
base=$(realpath -e "$1")
out=$(realpath -m "$2")
case "${3:-bounded}" in
 bounded) mode=--bounded-only;;
 full) mode="";;
 prototype) mode=--prototype-only;;
 *) echo "Invalid mode"; exit 2;;
esac
[[ -f "$base/P8_HARMONIC_HN5_DIV_TARGET/QH_INPUT_SHA256.txt" ]]
[[ -f "$base/bf_reference_t0p4.npz" ]]
mkdir "$out"
job=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION -u SBATCH_NTASKS -u SBATCH_CPUS_PER_TASK -u SBATCH_NODES -u SBATCH_ARRAY_INX sbatch --parsable --nodes=1 --ntasks=1 --cpus-per-task=32 --chdir="$out" "$pkg/run.slurm" "$pkg" "$base" "$out" "$mode")
printf '%s X_FEASIBILITY 32\n' "$job" | tee "$out/jobs.txt"
