Stage9Y-A: factorial manufactured Lamb operator verification
No production solve. One 8-rank ccmt diagnostic; numSteps=1; exits BEFORE
the first pressure solve after 12 probes. Existing 9R and 9V untouched.
Required: Python 3, numpy, scipy (SymPy optional for symbolic regeneration).
Use existing archived 9R32 baseline with original manifest and checkpoints.

python3 Stage9Y/Stage9Y.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9Y_OPERATOR_CCMT8
python3 Stage9Y/Stage9Y.py check --out ORIGINAL_PHYSALIS_9Y_OPERATOR_CCMT8
bash Stage9Y/submit_Stage9Y.sh ORIGINAL_PHYSALIS_9Y_OPERATOR_CCMT8
python3 Stage9Y/Stage9Y.py analyze --out ORIGINAL_PHYSALIS_9Y_OPERATOR_CCMT8
python3 Stage9Y/Stage9Y.py collect --out ORIGINAL_PHYSALIS_9Y_OPERATOR_CCMT8 --archive NEKPHYSALIS_STAGE9Y_RESULTS.tar.gz

Expected SY_COMPLETE: 12 manufactured probes complete
8 rank files, 1944 rows, 17 columns. Empty rank files possible.
6 probes each for classical n=1 and actual 9R HN5:
BASE, P_REG, U_REG, UP_REG_ZERO, UP_REG_FORCED, P_CORE_C2.
P_REG and U_REG are diagnostic and may alter interior pressure-cage target
values or deep-solid velocity values. P_CORE_C2 preserves original
pressure values for s>=s0, including pressure cage; all exterior nodes
are identical within each family. Masks select diagnostic rows, not a
new solved BVP. The source-only delta is independently analytic.
No fictitious forcing is added to production cases.
All zero-source mixed probes are diagnostics, not exact extended PDEs.
The inherited PLAN4 steady volume test is not the complete transient PPE.
X4 weak integrals use local basis functions and exact interface fluxes;
not a new cut-cell operator.
Compare old 32-rank 9X controls with new 8-rank results before ranking.
The signed factorial closure should be small for linear operators.
The new MPI runtime has not been tested locally. Both complete set.usr
and plan4.f objects compile with generated SIZE and PARALLEL.default.
No full run or actual manufactured BVP solve in this package; joint
optimization and solved BVP are next only after isolating responses.
Optional symbolic regeneration: python3 Stage9Y/sy_regular_symbolic.py
creates a separate JSON and does not overwrite the runtime basis.
