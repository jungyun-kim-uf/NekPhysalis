#!/bin/bash
set -euo pipefail
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 10B_result_dir 10D_result_dir fresh_output_dir" >&2
    exit 2
fi
code="$(cd "$(dirname "$0")" && pwd)"
b="$(realpath "$1")"
d="$(realpath "$2")"
mkdir "$3"
target="$(realpath "$3")"
pids=()
for case in CONTROL CUT_DEFECT FULL_DEFECT CUT_E5; do
    python3 "$code/Stage10F.py" --b "$b" --d "$d" --out "$target/$case" \
        --case "$case" >"$target/$case.log" 2>&1 &
    pids+=("$!")
done
rc=0
for pid in "${pids[@]}"; do wait "$pid" || rc=1; done
exit "$rc"
