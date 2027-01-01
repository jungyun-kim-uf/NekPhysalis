# TrackD05 — resolution-dependent sampling surfaces A3–D3

36 unique full-run cases. Direct submit, no separate smoke gate. All selected cage geometries were checked statically before packaging. Original A2–D2 inputs and
outputs are NOT modified. Shared h025 P6 jobs occur once in this package.

## Physics and inputs
A3 = A2-r1 (Uout-S1, rigid noncage interior, geometrical interior GL
pressure exclusion). B3 = B2 (Uout-S1, all noncage interior free).
C3 = C2 (Uin-S1, all noncage interior free).
D3 = D2 (both Uout-S1 and Uin-S1, all noncage interior free).
All have no pressure cage. The existing NOPIN core, including masked
pressure operator and velocity correction, is byte-identical to the
TrackD05 r1 core. No direct forcing, extra wall constraint, or penalty.
Fixed domain z/a=[-10,10], r/a=[0,10], original v/O/A/v BC,
a=0.005 cm, Uinf=1 cm/s, rho=1 g/cm3, mu=1e-4 g/(cm s), Re=100.
N=4 axisymmetric Lamb modes, original beta and pressure/velocity tolerances.
PN/PN-2: velocity degree P, lx1=P+1, lx2=lx1-2.
Active harmonic sampling radius q/a=1+1.5*(h/a)/P, q0/a=1.5.
The legacy unused fixed-radius extractor and other diagnostic rules are
not modified. The diagnostic CV surface remains at q/a=1.5 to permit the
same control-surface comparison.

| Study | h/a | P | Elements | q/a | MPI | dt | walltime |
|---|---:|---:|---|---:|---:|---:|---|
| Coarse | 1 | 3 | 20x10 | 1.5 | 32 | 1e-5 | 72 h |
| h | 1 | 6 | 20x10 | 1.25 | 32 | 1e-5 | 72 h |
| h | .5 | 6 | 40x20 | 1.125 | 32 | 1e-5 | 72 h |
| h,p | .25 | 6 | 80x40 | 1.0625 | 32 | 1e-5 | 72 h |
| h | .125 | 6 | 160x80 | 1.03125 | 32 | 1e-5 | 72 h |
| p | .25 | 3 | 80x40 | 1.125 | 32 | 1e-5 | 72 h |
| p | .25 | 9 | 80x40 | 1.0416666666666667 | 32 | 1e-5 | 72 h |
| p | .25 | 12 | 80x40 | 1.03125 | 64 | 5e-6 | 96 h |
| p | .25 | 15 | 80x40 | 1.025 | 64 | 5e-6 | 96 h |

Four variations at each resolution. BDF2, fixed dt, t_final=1; checkpoints
0.2,0.4,0.6,0.8,1 and adjacent last two diagnostic fields. Low-degree
dt and walltime match original fixed-domain cases. P12/15 dt matches the
later Burst baselines; 96 h walltime follows prior high-P resource policy.
No explicit account/QOS/partition. 32/64 MPI requested, not 32/64 OpenMP.
Runtime and stability are unverified; long high-order runs may need more time.

## Quadrature (r1)
Coarse h/a=1, P=3 uses original global GL64 at unchanged q/a=1.5.
Refined cases use the existing GL64 per element-intersection theta panel
rule from v1 as the sole production sampling rule. The active extractor
is restored from the original A2–D2 source except for its quadrature
array length and rule call. The coefficient equations, pressure mapping,
sampling interpolation and beta relaxation are unchanged.
There is no second coefficient evaluation, quadrature tolerance, runtime
quadrature audit, or additional runtime cage geometry termination.
The static cage geometry checks are retained; all 36 have q > max cage.
The diagnostic CV radius remains 1.5 as in the previous runs.
The angular quadrature identity tests are not a demonstration of
quadrature convergence for the actual numerical flow; that accuracy is
not yet verified. No changes to the solver or numerical tolerances.

## Submit on HiPerGator
Use a fresh directory. Default NEK_BASE is the same as the previous
TrackD05 package; adjust environment variable only if necessary.
Modules and mesh generation follow its working workflow.

    sha256sum -c --quiet SHA256SUMS.txt
    bash submit_all.sh --dry-run
    bash submit_coarse.sh
    bash submit_h.sh
    bash submit_p.sh

Or launch everything at once: bash submit_all.sh
A submission marker prevents duplicate shared P6 jobs.
Select e.g. bash submit_p.sh P12 or bash submit_h.sh h050.
Select one: python3 submit_cases.py one h025_P6_B3.
No run starts here on this machine; commands are for HPC.

## Postprocess and transfer
After actual final output, verify_NOPIN.py checks input matching,
cage clearance, native masks, native divergence output
and time/field integrity. RUN_COMPLETE status denotes completed output,
not accuracy validated or steady-state reached.
The original regional postprocessor is included with its same default
surface and volume quadratures; --strong-residual evaluates strong-form
BDF2 residual on independent sampling points. Native GL/GJ mass-inverted
D u RMS/Linf is directly measured at the final live solution (no replay),
in all pressure space, retained/excluded, exterior/interior, annuli and
cut/noncut regions. A3 may have a nonzero complete-space residual because
of excluded interior pressure rows.
postprocess_gll.py separately evaluates strong differential BDF2 momentum
at native GLL/GLJ element-local velocity nodes, not a native unmasked
discrete algebraic momentum residual. If the axis trace fails regularity
it explicitly reports rejected nodes; only valid nodes enter the RMS.
Apply identical postprocessors to the old reference cases for comparison.

    python3 postprocess.py --strong-residual
    python3 postprocess_gll.py
    python3 plot_refinement.py
    # Optional fixed-radius baseline CSV overlay:
    # python3 plot_refinement.py --baseline /path/to/old_h/upcage_summary.csv --baseline /path/to/old_p/upcage_summary.csv
    bash collect_results.sh
    # if large, collect group only:
    bash collect_results.sh --group h025_P12
    # native endpoint snapshot files only when required:
    bash collect_results.sh --endpoint h025_P6_B3

No raw fields are included by default in summary collection. Inspect
case_status.csv, histories and steady-state behavior
before claiming convergence. Exact native unmasked momentum including
actual EXT/BDF temporal discrete operators is not computed by the strong
postprocessors; this package makes no claim that such residual is solved.

## Provenance and validation scope
Actual local archived TrackD05 P-refinement r1 package and h/p audit
results were used. GitHub refresh latest retrieved commit
e9d097a174f16a929122d15bcdbeecceba16c903; indexed search returned no
TrackD05 files. Baseline Fortran solver core manifest unchanged.
Static tests and analytic/manufactured quadrature/postprocess tests pass.
No GNU Fortran compiler is installed in this execution environment
(mpi wrapper exists but cannot invoke gfortran); actual Fortran compile,
MPI execution and nonlinear accuracy are NOT verified. The v1 HPC compilation succeeded but its extra quadrature termination
condition stopped the run; r1 removes it. r1 has not been compiled or run.
Reference: Gudmundsson & Prosperetti (2013), Section 5.6,
https://doi.org/10.1016/j.jcp.2012.08.049 (sampling surface near particle).
