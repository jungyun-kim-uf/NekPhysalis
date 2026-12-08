#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
stamp=$(date -u +%Y%m%dT%H%M%SZ)
archive="NekPhysalis_Stage_002_analytic_continuation_gate_results_${stamp}.tar.gz"
mkdir -p collected
if [[ -d results ]]; then python summarize.py; fi
# Keep raw checkpoints and full private core on HPC. Archive all compact metrics,
# source, logs, diagnostics, and manifests (including failed runs).
python collect_probes.py
paths=(collected)
[[ ! -d results ]] || paths+=(results)
[[ ! -d logs ]] || paths+=(logs)
tar -czf "$archive" "${paths[@]}"
sha256sum "$archive" >"$archive.sha256"
echo "$archive"; cat "$archive.sha256"
