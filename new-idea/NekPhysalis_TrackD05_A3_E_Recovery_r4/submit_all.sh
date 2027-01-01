#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
(cd A3 && bash submit_all.sh "$@")
(cd E && bash submit_all.sh "$@")
