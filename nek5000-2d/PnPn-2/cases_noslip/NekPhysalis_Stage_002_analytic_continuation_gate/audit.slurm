#!/bin/bash
#SBATCH --job-name=NP_002_audit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --array=0-5%5
#SBATCH --output=logs/NP002_audit_%A_%a.out
#SBATCH --error=logs/NP002_audit_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
orders=(3 5 6 8 10 12)
p=${orders[$SLURM_ARRAY_TASK_ID]}
python postprocess.py --baseline-module verified_baseline.py --root "$U20_ROOT" --bf "$BF_ROOT" --order "$p" --out "results/P$(printf '%02d' "$p")"
