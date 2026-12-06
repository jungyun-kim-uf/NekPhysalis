#!/usr/bin/env bash
#SBATCH --job-name=STAGE10G_AUDIT
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --time=01:00:00
#SBATCH --output=tg_audit_%j.out
#SBATCH --error=tg_audit_%j.err
set -euo pipefail
: "${G10_CODE:?}" "${G10_CAPTURE:?}" "${G10_AUDIT_OUT:?}"
[[ "${SLURM_NTASKS:-0}" == 1 && "${SLURM_CPUS_PER_TASK:-0}" == 32 ]] || exit 2
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32 BLIS_NUM_THREADS=32
srun --nodes=1 --ntasks=1 --ntasks-per-node=1 --cpus-per-task=32 --cpu-bind=cores \
    python3 "$G10_CODE/audit_capture.py" --capture "$G10_CAPTURE" --out "$G10_AUDIT_OUT" --threads 32
