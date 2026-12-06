#!/usr/bin/env bash
#SBATCH --job-name=T_AUDIT
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=02:00:00
#SBATCH --output=audit_%j.out
#SBATCH --error=audit_%j.err
set -euo pipefail
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
"$T_PYTHON" "$T_CODE/audit_T.py" --root "$T_ROOT" --out "$T_OUT"
