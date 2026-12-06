Stage9V: 9R PNPN temporal/spatial verification, four independent 32-rank full runs.
Do not use 9U or 9S as the baseline. The exact archived 9R 32-rank input manifest
and both t=.4/.8 fields are required. Original source directory is never modified.
No extra coupled defect correction, direct forcing, trace projection, source
restriction, or new .par keys. P8 ghost DATA and NPZ are preserved byte-for-byte.
P10/P12 HN5 DIV_TARGET maps retain the 9R objective weights, support and
quadrature; the discrete nodal regularizer and cage geometry vary with P.

Dependencies: Python >=3.9, NumPy, SciPy. Included local modules must stay together.
Unzip -n Stage9V.zip in the existing HPC run root.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

python3 Stage9V/NekPhysalis_stage9V_verify_32.py prepare \
 --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL \
 --out ORIGINAL_PHYSALIS_9V_FOUR_32_FULL

python3 Stage9V/NekPhysalis_stage9V_verify_32.py check \
 --out ORIGINAL_PHYSALIS_9V_FOUR_32_FULL

bash Stage9V/submit_Stage9V.sh ORIGINAL_PHYSALIS_9V_FOUR_32_FULL
squeue -u "$USER"

Cases: P8_R_DT10, P8_R_DT05, P10_R_DT05, P12_R_DT05.
Each uses 32 ranks, default account/QOS/partition, one node, cold start.
P8_R_DT10 completes at 80000 steps; all others 160000 steps.
All have t=.2,.4,.6,.8 field checkpoints.
Expected QH_COMPLETE markers: "80000 32" or "160000 32".
Existing case directories are never overwritten. Never relax runtime safety
checks to force completion. If a case fails, preserve logs; generate a new
output root for a retry using --cases NAME if needed.

After completion:
python3 Stage9V/NekPhysalis_stage9V_verify_32.py analyze \
 --out ORIGINAL_PHYSALIS_9V_FOUR_32_FULL

cat ORIGINAL_PHYSALIS_9V_FOUR_32_FULL/stage9v_analysis/stage9v_audit.json

Recommended archive collection per case:
for C in P8_R_DT10 P8_R_DT05 P10_R_DT05 P12_R_DT05; do
 python3 Stage9V/NekPhysalis_stage9V_verify_32.py collect \
  --out ORIGINAL_PHYSALIS_9V_FOUR_32_FULL --case "$C" \
  --archive "NEKPHYSALIS_STAGE9V_${C}_RESULTS.tar.gz"
done
Each per-case archive contains its own inputs/results plus shared reference
files/config and the summary. They can be inspected independently; merge
the four matching roots before using full-root check. Avoid recompressing
.tar.gz; split any oversized file directly with split -b 100M -d -a 3.
Or collect one full archive (omit --case), but it may be large.
No original checkpoint data is deleted.

Stage9U_verified_audit.json: actual independently evaluated 9R/9U raw fields,
BF stored reference, defect histories and source archive audit.
Stage9V_preflight.json: actual 9R input verification, generated input checksums,
native frozen-target preflight, and Fortran object compilation status.
Do not interpret frozen-target metrics as predicted full-run performance.
The stage9v analyzer includes temporal coefficient-lag samples, same-time
BF harmonic errors, actual native-cut trace decomposition, and pairwise
velocity differences. Trace contributions include coupling lag and physical
departure from local Lamb approximations; they are not PDE residuals.
BF comparison uses the previously validated stored interpolation at t=.4;
the original raw curved BF mesh was not reinterpolated for this audit.

Validation: exact archived 9R 166 inputs and two binaries verified;
all 4 complete generated case manifests verified (167 paths each);
151 private core files unchanged per case; all 4 set.usr compiled to
gfortran objects with actual archived includes and PARALLEL.default;
no complete MPI link or Stage9V CFD runtime tested here.
P10/P12 map coefficient regeneration may differ at floating-point roundoff
across BLAS versions; their own generated manifest is authoritative.
P12 at 32 ranks is requested here, while older 9P P12 used 64 ranks.
32-rank memory and runtime are not verified.
