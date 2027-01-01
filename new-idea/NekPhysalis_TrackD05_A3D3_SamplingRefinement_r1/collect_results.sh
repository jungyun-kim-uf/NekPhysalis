#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 collect_results.py "$@"
