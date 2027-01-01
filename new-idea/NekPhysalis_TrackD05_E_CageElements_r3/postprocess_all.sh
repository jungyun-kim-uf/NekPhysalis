#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 postprocess.py --strong-residual
python3 postprocess_gll.py
python3 plot_refinement.py "$@"
python3 plot_native_regional.py
