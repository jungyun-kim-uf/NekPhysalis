#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 submit_cases.py coarse "$@"
