#!/bin/bash
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 BASE NEW_OUTPUT"; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
BASE=$(realpath "$1")
OUT=$(realpath -m "$2")
[[ -f "$BASE/P8_HARMONIC_HN5_DIV_TARGET/QH_INPUT_SHA256.txt" ]] || { echo "Missing baseline"; exit 2; }
[[ ! -e "$OUT" ]] || { echo "Output exists; choose a fresh directory"; exit 2; }
(cd "$HERE" && sha256sum -c INPUT_SHA256.txt)
mkdir "$OUT"
cp "$HERE/run.slurm" "$OUT/run.slurm"
cd "$OUT"
jid=$(env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION -u SBATCH_ARRAY_INX -u SBATCH_DEPENDENCY sbatch --parsable --nodes=1 --ntasks=1 --cpus-per-task=32 "$OUT/run.slurm" "$HERE" "$BASE" "$OUT")
printf '%s Y_INTERFACE\n' "$jid" | tee jobs.txt
