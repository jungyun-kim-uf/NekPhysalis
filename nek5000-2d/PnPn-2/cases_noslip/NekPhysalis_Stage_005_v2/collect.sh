#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
# Keep previous collected snapshots rather than overwriting.
if [[ -d collected ]]; then mv collected "collected_$(date -u +%Y%m%dT%H%M%SZ)"; fi
python collect.py
python analyze005.py
python compare005.py
stamp=$(date -u +%Y%m%dT%H%M%SZ)
file="NekPhysalis_Stage_stage005_v2_results_${stamp}.tar.gz"
tar -czf "$file" collected local_hp.csv local_warp.csv local_study.log replay004.csv actual_coefficients.json maps.json README.md VALIDATION_CHECKLIST.md test_native.log test_analysis.log test_native_v2.log test_analysis_v2.log previous_evidence
sha256sum "$file" > "$file.sha256"
ls -lh "$file" "$file.sha256"
