#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c --quiet SHA256SUMS.txt
for c in A2 B2 C2 D2; do
  (cd "$c"; sha256sum -c --quiet INPUT_SHA256SUMS.txt
   test ! -e RUN_STARTED; test ! -e CORED_SUBMITTED_JOBID
   test ! -e RUN_COMPLETE.json; test ! -e .nek_uniformmesh)
done
for c in A2 B2 C2 D2; do
  (cd "$c"; sbatch --parsable set.slurm > CORED_SUBMITTED_JOBID; echo "$c $(cat CORED_SUBMITTED_JOBID)")
done
