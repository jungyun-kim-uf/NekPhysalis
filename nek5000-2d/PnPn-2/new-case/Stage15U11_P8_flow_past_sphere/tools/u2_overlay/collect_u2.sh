#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
job=${1:?job ID}; [[ "$job" =~ ^[0-9]+$ ]]
out=results_u2_$job; test -d "$out"
python3 analyze_u2.py "$out" || true
sacct -j "$job" -o JobID,JobName,State,Elapsed,ElapsedRaw,AllocCPUS,TotalCPU,MaxRSS,ExitCode,NodeList > "$out/sacct.txt" || true
scontrol show job "$job" > "$out/scontrol.txt" 2>&1 || true
archive="U2_BENCH_${job}_$(date +%Y%m%d_%H%M%S).tar.gz"
files=("$out" src SHA256SUMS.txt benchmark.slurm analyze_u2.py select_candidate.py README_U2.md build_mpi.sh)
for f in "u2_${job}.out" "u2_${job}.err" "build_${job}.log"; do [[ ! -f "$f" ]] || files+=("$f"); done
tar --exclude='*.bin' --exclude='*.mod' -czf "$archive" "${files[@]}"
sha256sum "$archive" > "$archive.sha256"
printf '%s\n' "$archive" "$archive.sha256"
