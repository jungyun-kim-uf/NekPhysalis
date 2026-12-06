#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
set -euo pipefail
[[ ${SLURM_CPUS_PER_TASK:-0} == 32 ]] || { echo 'Require 32 allocated CPUs'; exit 2; }
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
HERE=$1; BASE=$2; CASE=$3; MODES=$4
python3 "$HERE/validate_11A.py" --out "$CASE/selftest.json" --threads 32
python3 "$HERE/interface_11A.py" --base "$BASE" --out "$CASE/analysis" --modes "$MODES" --order 32 --rings 33 --iters 20 --threads 32
python3 "$HERE/audit_11A.py" --folder "$CASE/analysis" --bf "$BASE/bf_reference_t0p4.npz" --out "$CASE/final_report.json" --threads 32
printf '32 CPU cores; local comparator only; inspect final_report.json\n' > "$CASE/A11_COMPLETE"
