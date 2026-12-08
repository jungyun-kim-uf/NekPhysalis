#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
# Keep previous collected snapshots rather than overwriting.
if [[ -d collected ]]; then mv collected "collected_$(date -u +%Y%m%dT%H%M%SZ)"; fi
python collect.py
python compare.py
stamp=$(date -u +%Y%m%dT%H%M%SZ)
file="NekPhysalis_Stage_003_bounded_transfer_gate_results_${stamp}.tar.gz"
tar -czf "$file" collected screen.csv actual_coefficients.json maps.json README.md VALIDATION_CHECKLIST.md
sha256sum "$file" > "$file.sha256"
ls -lh "$file" "$file.sha256"
