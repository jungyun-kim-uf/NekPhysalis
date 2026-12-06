# Stage11A — two-sided physical response and scalar-product closure audit

## Decision
Both actual local GL32 / 33-ring calculations were completed before delivery.
**Do not repeat Stage10Z or submit a new global CFD.** This package is a new
steady, local, two-sided variational comparator, not a global Nek5000 solver.
Physical acceptance fails. No production promotion.

## Mathematical change
The outer region retains the Stage10Y/Z P8 velocity / continuous P6 pressure
residual space, HN5 original Lamb enrichment and actual corrected scalar-product
extraction at q/a=1.14. Inner annulus is 1 <= s/a <= 1.10.
The inner field has independent physical homogeneous Lamb amplitudes d and
particular transport, while the outer enrichment amplitudes c obey extraction.
The forced radial transport has zero wall state. The new mortar uses **total**
traction (not Z's correction relative to outer homogeneous Lamb traction).
The outer momentum, continuity, interface velocity moments, inner total traction
balance and outer extraction equations are solved simultaneously. Inner mean
pressure is set by the mean normal traction multiplier, not a new pressure pin.
There are 985 unknowns for HN5 and 997 for HN8. HN8 adds n=6..8 to inner and
mortar spaces, not outer HN5 extraction; this is a diagnostic truncation
comparison, not a polynomial-order test. Both use the same corrected outer
boundary data as Stage10Z (9R-derived, zero net flux, not BF-fitted).
Live sources use steady convection from the current piecewise physical solution.
No BDF/AB, no new .usr or core modification, no raw SEM physical wall trace.
Since d and c are independent, this is NOT an original Physalis production
closure unless d[:10] agrees with c. No force computed from c is promoted.

## Novel diagnostic
Using exact forced radial ODE transport with the same source between 1.10 and
1.14, split c-d[:10] into signed interface Cauchy-state jump and annular
ODE-consistency defect. Split interface term into velocity, radial tangential
derivative, and pressure state. Compare to actual shell scalar product with
the exact same extraction quadrature; also report independent quadrature
difference. Norms do not add. Annular defect can include strong momentum,
divergence, finite modal/source truncation, interpolation and quadrature.
A weak multiplier is not a strong stress trace. This decomposition does not
prove the cause of pressure error globally.

## Results already computed
Read validation/GL32_HN5_report.json and GL32_HN8_report.json, including gates,
source fixed-point history and signed Cauchy-defect vectors. GL24 17-ring
comparison reports are hn5_local_report.json and hn8_local_report.json;
GL24 HN5 stopped at 12 updates, not source-converged. GL32 both met 1e-5 source
criterion. Exact Lamb and independent nonzero Stokes correction checks, and
independent generalized forced ODE/gradient checks are included. Correction is
small relative to total manufactured field; correction-relative error also
reported. No BF input to solution assembly, forcing or coefficient closure;
BF used only for diagnostic metrics. No global time-dependent proof.
The delivered local runs used 4 BLAS threads. Default HPC launch allocates
32 CPUs per case. The two cases are independent, no arrays or dependencies.

## Optional HPC reproduction (not required to obtain the already computed results)
From the existing root:
```
sha256sum -c Stage11A_SHA256.txt
unzip -n Stage11A.zip
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
python3 -c "import numpy, scipy, threadpoolctl"
bash Stage11A/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_11A_INTERFACE32_NEW
cat ORIGINAL_PHYSALIS_11A_INTERFACE32_NEW/jobs.txt
find ORIGINAL_PHYSALIS_11A_INTERFACE32_NEW -name A11_COMPLETE -print
tar -czf NEKPHYSALIS_STAGE11A_RESULTS.tar.gz ORIGINAL_PHYSALIS_11A_INTERFACE32_NEW
gzip -t NEKPHYSALIS_STAGE11A_RESULTS.tar.gz
```
Optional third launcher argument `5` or `8` selects one case. Completion marker
means the numerical work completed, not that physical gate passed. No rerun
on failure without inspecting logs. Original baseline is read only.

Audit-only reproduction on supplied states (no nonlinear solve):
```
python3 Stage11A/audit_11A.py --folder Stage11A/validation/GL32_HN8_state \
  --bf "$BASE/bf_reference_t0p4.npz" --out audit_11A_HN8_replay.json --threads 32
```
For HPC use the default 32-CPU allocation; do not run heavy work on the login
node. For audit-only the job can be submitted through a 32-CPU allocation.
The state directory includes the final NPZ and raw report; audit uses only final
state for Cauchy decomposition and stored coefficients for wall traction replay.

## Limits / next gate
Inner/outer closure mismatch remains about 2.9%; pressure trace contribution
dominates this local Cauchy-defect decomposition. Do not use a recovered or
arbitrarily pinned pressure to make the extraction match. A future candidate
must improve the actual outer stress/pressure trace approximation consistently
with the mixed weak equations, retain independent shell extraction, and pass
all physical metrics and matching before global implementation.
The 1e-3 Pa interface traction threshold and 1e-8 coefficient matching threshold
are diagnostic choices. They do not replace the established BF targets.
