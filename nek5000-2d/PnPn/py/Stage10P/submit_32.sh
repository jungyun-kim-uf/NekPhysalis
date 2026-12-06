#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 || $# == 4 ]] || { echo "Usage: $0 VERIFIED_9R_ROOT BF_P24_XUP NEW_ROOT [STEPS]" >&2; exit 2; }
export P_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export P_PYTHON="$(command -v python3)"
base="$(realpath -e "$1")"
bf="$(realpath -e "$2")"
out="$(realpath -m "$3")"
steps="${4:-80000}"
[[ ! -e "$out" ]] || { echo "Output exists: $out" >&2; exit 2; }
"$P_PYTHON" -c 'import numpy, scipy, threadpoolctl'
printf '%s  %s\n' 0d061ca9bbdabc68fb7872b6bf447dfd14a84925c0e85a9e5469e4be942b53f6 "$bf" | sha256sum -c -
# Input generation is not a scheduled CFD run; avoid using 32 BLAS threads on login.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$P_PYTHON" "$P_CODE/prepare_P.py" --baseline "$base" --out "$out" --steps "$steps"
# Honor cluster defaults even if old shell variables override them.
while IFS= read -r var; do unset "$var"; done < <(compgen -v | grep '^SBATCH_' || true)
id=$(sbatch --parsable --export=ALL --chdir="$out" --job-name=P0_MODEL_Q106 \
    --output="$out/P0_MODEL-%j.out" --error="$out/P0_MODEL-%j.err" \
    "$P_CODE/offline_32.slurm" model_P.py --bf "$bf" --reference "$out/bf_reference_t0p4.npz" --out "$out/P0_MODEL")
printf '%s %s\n' P0_MODEL "$id" | tee -a "$out/jobs.txt"
for name in P10_NEAR P16_NEAR P20_NEAR P20_FAR_CONTROL; do
    id=$(sbatch --parsable --chdir="$out/$name" "$out/$name/set.slurm")
    printf '%s %s\n' "$name" "$id" | tee -a "$out/jobs.txt"
done
