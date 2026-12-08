#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
stamp=$(date -u +%Y%m%dT%H%M%SZ)
archive="NekPhysalis_Stage_002_allP_probe_results_${stamp}.tar.gz"
if [[ -d results ]]; then python summarize.py; fi
# Preserve any previous combined collection; never silently mix outputs.
if [[ -e collected_all_002 ]]; then mv collected_all_002 "collected_all_002_previous_${stamp}"; fi
python lowP_addon/collect_probes_all.py
paths=(collected_all_002 lowP_addon)
[[ ! -d results ]] || paths+=(results)
[[ ! -d logs ]] || paths+=(logs)
tar -czf "$archive" "${paths[@]}"
sha256sum "$archive" >"$archive.sha256"
echo "$archive"; cat "$archive.sha256"
