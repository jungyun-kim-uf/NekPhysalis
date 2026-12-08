#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
id=${1:?Provide SLURM job ID}
[[ $id =~ ^[0-9]+$ ]]
a="U11_FLOW_PAST_SPHERE_${id}.tar.gz"; [[ ! -e $a ]]
if command -v sacct >/dev/null 2>&1; then
 sacct -j "$id" --format=JobID,State,Elapsed,AllocCPUS,TotalCPU,MaxRSS,ExitCode -P > "sacct_${id}.txt" 2>&1 || true
fi
files=(SOURCE_SHA256SUMS.txt CASE_META.json SIZE set.box set.par set.usr set.slurm set.raw.slurm tools tests STAGE12 set.re2 set.ma2 makenek prepare_mesh.sh build_native_lib.sh collect_results.sh submit_checked.sh README.md core/physalis)
for f in "sacct_${id}.txt" SESSION.NAME HELPER_SHA256SUMS.txt window.txt checkpoint_path.txt "slurm_${id}.log" "slurm_${id}.raw.log" "slurm_${id}.err" build_native.log build_physalis.log build.log native_symbols.txt build_pass.txt "benchmark_$id" "results_full_$id" field_export_report.json drag.dat surface_history.dat set.nek5000 set0.f?????; do [[ ! -e $f ]] || files+=("$f"); done
# Keep XUP fields + diagnostics; huge checkpoint and raw field audit files stay on HPC.
tar --exclude='u10r_step4000_reference.xup' --exclude='*.bin' --exclude='*.raw' --exclude='*.o' --exclude='*.mod' --exclude='__pycache__' -czf "$a" "${files[@]}"
sha256sum "$a" > "$a.sha256"
echo "$a"
