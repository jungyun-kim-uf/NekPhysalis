#!/bin/bash
#SBATCH --job-name=td05_fill
#SBATCH --account=ccmt
#SBATCH --qos=ccmt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64gb
#SBATCH --time=12:00:00
#SBATCH --output=fill_%j.log
cd "$SLURM_SUBMIT_DIR"
module load python 2>/dev/null || true
NJOBS=16 bash run_fill.sh
