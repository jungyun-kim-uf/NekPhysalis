#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
job=$(bash submit_audit.sh)
echo "Audit array submitted: $job"
export AUDIT_JOB_ID=${job%%;*}
[[ "$AUDIT_JOB_ID" =~ ^[0-9]+$ ]] || { echo 'Could not parse audit job id'; exit 1; }
bash submit_probes.sh "$@"
