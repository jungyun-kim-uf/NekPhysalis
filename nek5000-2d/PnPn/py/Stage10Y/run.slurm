#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --job-name=Y_INTERFACE
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
[[ ${SLURM_CPUS_PER_TASK:-0} == 32 ]] || { echo "Require 32 CPU cores"; exit 2; }
python3 "$1/interface_Y.py" --base "$2" --out "$3/analysis" --threads 32 --order 32
python3 "$1/audit_Y.py" --base "$2" --run "$3/analysis" --threads 32
printf '32 cores; local prototype only; read physical_gate.json\n' > "$3/Y_COMPLETE"
