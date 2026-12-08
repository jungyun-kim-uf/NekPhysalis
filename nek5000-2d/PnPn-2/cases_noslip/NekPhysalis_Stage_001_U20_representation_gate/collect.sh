#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
python summarize.py
stamp=$(date -u +%Y%m%dT%H%M%SZ)
a="NekPhysalis_Stage_001_U20_representation_gate_results_${stamp}.tar.gz"
tar -czf "$a" results logs
sha256sum "$a" > "$a.sha256"
echo "$a"; cat "$a.sha256"
