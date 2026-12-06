#!/usr/bin/env bash
set -euo pipefail
[[ $# -ge 2 && $# -le 4 ]] || { echo "usage: $0 BASE OUT [steps=1000] [suite|short|mms|matched|pulse]" >&2; exit 2; }
here="$(cd "$(dirname "$0")" && pwd -P)"
base="$(realpath "$1")"
out="$(realpath -m "$2")"
steps="${3:-1000}"
mode="${4:-suite}"
python="$(command -v python3)"
"$python" -c 'import numpy, scipy, threadpoolctl'
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_DEPENDENCY SBATCH_ARRAY_INX
"$python" "$here/prepare_Q.py" --baseline "$base" --out "$out" --steps "$steps" --mode "$mode"
mapfile -t cases < <("$python" -c 'import json,sys;print("\n".join(json.load(open(sys.argv[1]))))' "$out/QH_PAIR.json")
(( ${#cases[@]} >= 1 && ${#cases[@]} <= 5 )) || exit 2
printf 'job_id case\n' > "$out/jobs.txt"
for name in "${cases[@]}"; do
    id="$(sbatch --parsable --chdir="$out/$name" "$out/$name/set.slurm")"
    printf '%s %s\n' "$id" "$name" | tee -a "$out/jobs.txt"
done
