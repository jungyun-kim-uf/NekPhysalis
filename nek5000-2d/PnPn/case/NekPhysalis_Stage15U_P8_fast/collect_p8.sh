#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
job="${1:?Usage: bash collect_p8.sh JOB_ID [--full]}"
[[ "$job" =~ ^[0-9]+$ ]]
out="results_p8_${job}"
test -d "$out"
stamp=$(date +%Y%m%d_%H%M%S)
snap="P8_FAST_ANALYSIS_${job}_${stamp}"
mkdir "$snap"
# Source and version manifests.
for f in README.md NATIVE_PNPN_PORT.md SHA256SUMS.txt set.slurm submit_p8.sh build_mpi.sh \
 select_candidate.py postprocess.py postprocess_all.py audit_mpi_gate.py collect_p8.sh \
 stage15u_reference_history.csv source_changes.diff tests.log tests/test_fast_kernels.f90; do
 [[ ! -f "$f" ]] || cp --parents "$f" "$snap/"
done
find src -maxdepth 1 -type f \( -name '*.f90' -o -name '*.c' \) -exec cp --parents {} "$snap/" \;
for f in "full_p8_${job}.out" "full_p8_${job}.err" "build_${job}.log" submitted_job.txt; do
 [[ ! -f "$f" ]] || cp "$f" "$snap/"
done
squeue -j "$job" > "$snap/squeue.txt" 2>&1 || true
sacct -j "$job" --format=JobID,State,Elapsed,ElapsedRaw,Timelimit,AllocCPUS,CPUTime,TotalCPU,MaxRSS,ExitCode > "$snap/sacct.txt" 2>&1 || true
# Postprocessing can fail if no steps yet; logs still archived.
python3 postprocess_all.py "$job" --output "$snap/postprocessing" > "$snap/postprocessing.log" 2>&1 || true
while IFS= read -r -d '' f; do
 cp --parents "$f" "$snap/"
done < <(find "$out" -type f \( -name '*.log' -o -name '*.json' -o -name 'RUN_OK' -o -name 'selected_mode.txt' -o -name 'performance_history.csv' \) -print0)
archive="${snap}.tar.gz"
tar -czf "$archive" "$snap"
gzip -t "$archive"
sha256sum "$archive" > "$archive.sha256"
ls -lh "$archive" "$archive.sha256"
if [[ "${2:-}" == "--full" ]]; then
 # Include only audited complete triples from production; archive each milestone separately.
 d="$out/full"
 if [[ -d "$d" ]]; then
  for end in $(seq 1000 1000 40000); do
   if [[ ! -f "$d/s32.step${end}.rank31.bin" ]]; then continue; fi
   if ! python3 audit_mpi_gate.py "$d" "$((end-2))" "$((end-1))" "$end"; then continue; fi
   batch=()
   for s in "$((end-2))" "$((end-1))" "$end"; do
    for r in $(seq 0 31); do batch+=("$d/s32.step$s.rank$r.bin"); done
   done
   name="P8_FAST_${job}_checkpoint_${end}.tar.gz"
   tar -czf "$name" "${batch[@]}"
   gzip -t "$name";sha256sum "$name" > "$name.sha256"
  done
 fi
fi
