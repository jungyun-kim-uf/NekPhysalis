#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
[[ ${SLURM_CPUS_PER_TASK:-0} == 32 ]] || { echo 'Require 32 allocated CPU cores'; exit 2; }
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
python3 "$1/interface_Z.py" --base "$2" --out "$3/analysis" --mode "$4" --threads 32 --order 32 --rings 17 --iters 20
printf '32 CPU cores; local prototype only; inspect report.json\n' > "$3/Z_COMPLETE"
