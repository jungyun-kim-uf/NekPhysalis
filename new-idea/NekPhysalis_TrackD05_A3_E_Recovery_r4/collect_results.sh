#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
# Separate compact archives; no raw fields by default.
(cd A3 && bash collect_results.sh)
(cd E && bash collect_results.sh)
