#!/bin/bash
set -euo pipefail
[[ $# == 2 || $# == 3 ]] || { echo "Usage: $0 BASE NEW_OUTPUT [all|5|8]"; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
BASE=$(realpath "$1")
OUT=$(realpath -m "$2")
[[ -f "$BASE/P8_HARMONIC_HN5_DIV_TARGET/QH_INPUT_SHA256.txt" && -f "$BASE/bf_reference_t0p4.npz" ]] || { echo "Missing verified baseline"; exit 2; }
[[ ! -e "$OUT" ]] || { echo "Output exists: choose a fresh directory"; exit 2; }
case "${3:-all}" in
  all) modes=(5 8);;
  5|8) modes=("$3");;
  *) echo "Invalid mode"; exit 2;;
esac
(cd "$HERE" && sha256sum -c INPUT_SHA256.txt)
mkdir "$OUT"
for mode in "${modes[@]}"; do
    CASE="$OUT/A11_HN${mode}"
    mkdir "$CASE"
    cp "$HERE/run.slurm" "$CASE/run.slurm"
    (
      cd "$CASE"
      jid=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION -u SBATCH_ARRAY_INX -u SBATCH_DEPENDENCY sbatch --parsable --nodes=1 --ntasks=1 --cpus-per-task=32 --job-name="A11_HN${mode}" "$CASE/run.slurm" "$HERE" "$BASE" "$CASE" "$mode")
      printf '%s A11_HN%s\n' "$jid" "$mode"
    ) | tee -a "$OUT/jobs.txt"
done
