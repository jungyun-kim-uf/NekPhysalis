#!/bin/bash
#SBATCH --job-name=X_FEASIBILITY
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
[[ "${SLURM_CPUS_PER_TASK:-0}" == 32 ]]
pkg=$1
base=$2
out=$3
mode=${4---bounded-only}
cd "$pkg"
sha256sum -c INPUT_SHA256.txt > "$out/input_check.log"
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
export OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE
python3 -u "$pkg/feasibility_X.py" --base "$base" \
 --d "$pkg/inputs/ORIGINAL_PHYSALIS_10D_NATIVE32" \
 --capture "$pkg/inputs/ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW/full/P8_G_VECTOR_40000" \
 --out "$out/analysis" --threads 32 --order 32 ${mode:+$mode}
printf '32 CPUs; 0 CFD steps\n' > "$out/X_COMPLETE"
