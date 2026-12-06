Stage9X: diagnostic-only manufactured Stokes operator verification
Run from the existing 9R/9V parent directory. Python 3.9+, NumPy/SciPy.
All dependencies included. No changes to the previous case.
  python3 Stage9X/Stage9X.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9X_OPERATOR_32
  python3 Stage9X/Stage9X.py check --out ORIGINAL_PHYSALIS_9X_OPERATOR_32
  bash Stage9X/submit_Stage9X.sh ORIGINAL_PHYSALIS_9X_OPERATOR_32
  python3 Stage9X/Stage9X.py analyze --out ORIGINAL_PHYSALIS_9X_OPERATOR_32
  python3 Stage9X/Stage9X.py collect --out ORIGINAL_PHYSALIS_9X_OPERATOR_32 --archive NEKPHYSALIS_STAGE9X_RESULTS.tar.gz
Collect can also capture a failed run without analyze.
One job, 32 MPI ranks, five sequential probes before the first pressure solve.
Intentional normal exit using nek_die(0). Existing set.par unchanged; not a full run.
X1 classical and HN5 zero-source defects with old 9R interior extension.
X2 same with etaI=.001; 9W quadrature. X3 classical regular velocity and
pressure extension with analytically evaluated independent forcing and div(f).
X4 physical exterior weak residual: independent Python quadrature, test
basis vanishes on rectangular element faces, exact wall flux included;
classical sphere only. Not a new cut-cell solver.
Native probe exports 5*2*81 rows, with actual velocity masks and pressure
mask reconstructed from the actual pressure mask and union of mi/mc.
Momentum uses OPHX+OPGRAD-BM1*f; OPDIV; scalar AXHELM+BM1*div(f);
PLAN4 steady volume CDTP(f-nu curlcurl(u))-AXHELM(p).
No transient terms, QTL or full outer boundary flux/ORTHO. These are local
operator defects, not full time-discrete PPE residual or solved MMS error.
Artificial smooth cutoff at s=5..6 outside local operator stencil.
X1/X2 have no independently manufactured interior source, so full-region
zero-source defects cannot be interpreted as truncation error of an exact
extended PDE. X3 tests a different forced extension; compare with care.
Pressure and velocity manufactured values do not overwrite live solution.
X4 weak norms are raw local dual vectors in dimensionless coordinates;
do not compare their magnitudes directly with native mass-normalized norms.
Native MPI build/link/runtime not tested here. Full set.usr and modified
plan4.f object compilation passed on archived inputs, PARALLEL.default.
Do not treat offline improvements as full-run accuracy.
