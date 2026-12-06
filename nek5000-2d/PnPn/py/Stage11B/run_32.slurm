#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
set -euo pipefail
HERE="$1"; BASE="$2"; OUT="$3"; MODE="$4"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-32}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export BLIS_NUM_THREADS="$OMP_NUM_THREADS"
flags=()
if [[ "$MODE" == dg ]]; then flags+=(--dg); fi
python3 "$HERE/overlap_11E.py" --base "$BASE" --out "$OUT/analysis" --extent 4 --radius 1.60 --extract 1.50 --modes 16 --nr 41 --quad 16 --iters 50 --threads "$OMP_NUM_THREADS" "${flags[@]}"
printf 'local steady diagnostic completed; not production acceptance\n' > "$OUT/E11_COMPLETE"
