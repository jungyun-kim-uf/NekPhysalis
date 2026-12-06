#!/usr/bin/env bash
set -euo pipefail
pkg="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="$(cd "${1:?Usage: submit_Stage10E.sh OUT}" && pwd)"
python3 "$pkg/Stage10E.py" check --out "$out"
for ca in E1_U_ONLY E2_P_CORE E3_UP_CORE E4_UP_ALL E5_UP_SOLVED; do
    test -d "$out/$ca"
    if find "$out/$ca" -mindepth 1 -maxdepth 1 -type f -print -quit | grep -q .; then
        echo "Refusing to reuse populated case $out/$ca; use fresh output directory." >&2
        exit 1
    fi
done
cd "$out"
env -u SBATCH_ACCOUNT -u SBATCH_QOS -u SBATCH_PARTITION sbatch "$pkg/Stage10E.slurm" "$pkg" "$out"
