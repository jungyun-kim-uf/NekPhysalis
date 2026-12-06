#!/usr/bin/env bash
set -euo pipefail
[[ $# == 1 ]] || { echo "Usage: $0 STAGE10P_ROOT" >&2; exit 2; }
export P_CODE="$(cd "$(dirname "$0")" && pwd -P)"
export P_PYTHON="$(command -v python3)"
root="$(realpath -e "$1")"
out="$root/stage10p_analysis_$(date +%Y%m%d_%H%M%S)"
"$P_PYTHON" -c 'import numpy, scipy, threadpoolctl'
while IFS= read -r var; do unset "$var"; done < <(compgen -v | grep '^SBATCH_' || true)
id=$(sbatch --parsable --export=ALL --chdir="$root" --job-name=P_AUDIT \
    --output="$root/P_AUDIT-%j.out" --error="$root/P_AUDIT-%j.err" \
    "$P_CODE/offline_32.slurm" audit_P.py --root "$root" --out "$out")
printf '%s %s\n' P_AUDIT "$id" | tee -a "$root/audit_jobs.txt"
