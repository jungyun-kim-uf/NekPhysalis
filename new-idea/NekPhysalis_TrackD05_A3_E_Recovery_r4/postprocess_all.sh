#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
# First run regional diagnostics: works even for incomplete/failed jobs.
(cd E && python3 plot_e4.py)
# Same existing postprocessors as before, with no mixing of timestep runs.
for d in A3 E; do
  (cd "$d" && python3 postprocess.py --strong-residual && python3 postprocess_gll.py)
done
