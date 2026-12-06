# Stage11O O6/O7 — reconstructed local prototype
NOT the lost original Stage11O source. Rebuilt from the supplied verified Stage11J–11L archive.
The previous O6/O7 reports and exact source were not present in this session. Results generated here
are new results, not the previous O6/O7 measurements. Not a global Nek5000 implementation.

## Configuration
- axisymmetric stationary sphere, a=0.005 m, U=1 m/s, nu=1e-4 m²/s.
- patch [-4,4] x [0,4] (in units of a), 32 background elements.
- Remove bottom row i=L-2..L+1, and second row i=L-1,L (6 elements).
- 26 active full elements, P8/P6 discontinuous pressure, HN24, R=q=2.4a.
- Axisymmetric conservative L2 transfer with exact analytical interface vertices and axis condition.
- Coefficient feedback from actual outer pressure and tangential velocity, matching inner moments.
- Radial nodes=65 (new reconstruction choice; original count not available).
- Physical time step 2e-5 s, dimensionless step=0.004.
- Archived E2 boundary, flux corrected, no BF used in solve.
- The 37 candidate partial-shell radii include empty shells, which are skipped.
  The original O6/O7 shell rule and radial resolution are not known; don't compare maxima as identical tests.

## Run from this folder
Dependencies: Python 3, numpy, scipy, threadpoolctl (archived auxiliary modules may require matplotlib).
```
python3 smoke_11O_rebuilt.py
python3 steady_11O_rebuilt.py --name O6_new --degree 8 --pdegree 6 --modes 24 --nr 65 --q 2.4 --transfer l2 --feedback coefficient
python3 transient_11O_rebuilt.py --name O7_new --degree 8 --pdegree 6 --modes 24 --nr 65 --step 0.004 --steps 100 --mature results/O6_new/last.npz --cold
```
Results are saved in new results directories; existing names are rejected.
The cold start is a local ramp to the archived steady boundary over 100 steps; not a global cold start.
Do not use the legacy 11J 2-element BC routines with the reconstructed geometry.
No original Stage11P Fortran code is supplied: its source was not recovered.

## Evidence
`smoke_result.json` is a new independent nonzero manufactured outer Stokes test with exact polynomial
boundary data. It verifies geometry, face projection, discrete momentum and continuity.
It is not a coupled nonlinear or BDF2 validation. See `O6_rebuilt_run.log` and results if present
for the actual current nonlinear calculation. No direct BF data is available.
The conditional comparison against E2 in the steady driver is not an independent BF comparison.
No production acceptance or global MPI verification is claimed.

## Current execution results
O6 rebuilt nonlinear calculation completed. Coupling residual 2.442048e-11;
independent extraction moment difference at q=2.4, HN24 relative 2.629389e-11;
maximum sampled partial-shell velocity RMS 8.870103e-05 m/s.
O7 rebuilt 100-step cold start completed, max overlap velocity RMS
6.191734e-05 m/s,
max coupling residual 1.982641e-15,
max inner modal residual 1.742200e-08.
Reports and solution states are included. The numerical tests are local and are not global CFD verification.
