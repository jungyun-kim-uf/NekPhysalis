#!/usr/bin/env bash
#SBATCH --job-name=NP10C
#SBATCH --account=ccmt
#SBATCH --qos=ccmt
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
set -euo pipefail
CODE="$1"
OUT="$2"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
test ! -e "$OUT/TC_COMPLETE"
python3 "$CODE/Stage10C.py" check --out "$OUT"
srun --ntasks=8 --ntasks-per-node=8 --cpus-per-task=1 --kill-on-bad-exit=1 python3 "$CODE/Stage10C.py" worker --out "$OUT"
python3 "$CODE/Stage10C.py" analyze --out "$OUT"
printf '%s\n' '8 workers complete; 0 CFD steps' > "$OUT/TC_COMPLETE"
