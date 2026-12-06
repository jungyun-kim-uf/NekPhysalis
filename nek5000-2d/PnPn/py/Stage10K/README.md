# Stage10K — history-recoupled local physical stress solver

## Scope / evidence

- Reuses the successful Stage10J full capture (40000 32), no CFD re-run, no changes to any old directory.
- Raw numerical field and Original Physalis HN5 extraction/lifts are retained. No wall velocity objective, exact wall trace, IBM direct forcing, BF fitting or post-solve production overwrite.
- Each local step solves a physical stress strong/weak/hybrid least-squares problem with the recorded baseline vector forcing plus the candidate perturbation. BDF2 perturbation is exact; AB convection perturbation is a collocated approximation, **not native dealiased CONVOP**.
- Recorded reference windows: 19998–20002 and 39998–40000. Beyond each window, the reference, its forcing, and outer patch boundary are frozen. This is an artificial continuation and not a global CFD trajectory at a new physical time.
- The original beta=0.01 relaxation is applied to the perturbation of extracted coefficients around the recorded reference sequence; no fixed-point coefficient elimination.
- Pressure mode enforces the native pressure equation on 24 strict cut-element interior free pressure rows, using the same BDF/AB perturbation and local mass-averaged curl-curl extrapolation. Global ORTHO, outer CBC/QTL and external response are frozen. The local pressure companion is not a complete global PLAN4 replay.
- pressure_div mode adds physical weak divergence=0 on those same rows. Other pressure/velocity DOFs are determined by the physical residual minimization. Exact equality on selected rows is not evidence of pointwise incompressibility.
- relaxed transition uses eta_j=1-(1-beta)^j for the E5-vs-BASE target map, beginning at eta=0. This is a candidate initialization treatment, not an established production algorithm. The coefficient-dependent exterior Lamb solution and extraction are unchanged.
- Local verification: 9 cases x two windows x 30 steps at Q24, plus K4/K8 at Q48. BDF2 history replay ~2.3e-16, independent polynomial curl-curl check ~1e-13. Collocated convection replay error ~34.7%; no claim of native AB equivalence. All 9 local cases fail the full physical promotion screen. Local runs used 1 BLAS thread, not MPI. Earlier K1–K5 reports predate the addition of optional map-transition/weak-constraint diagnostic keys; their formulation was instant E5. K3 was rerun sequentially after concurrent local process was killed, and completed.
- `validation_summary.json` includes Stage10J archive results and actual local calculations. `validation/` and `validation_q48/` contain per-case JSON and selected snapshots.

## Run on HPC, only if independent Q48 verification is wanted

From the existing research root with Python environment active:

```
sha256sum -c Stage10K_SHA256.txt
unzip -n Stage10K.zip
python3 -c "import numpy, scipy, threadpoolctl"
bash Stage10K/submit_32.sh \
 ORIGINAL_PHYSALIS_10B_RHS_FULL32 \
 ORIGINAL_PHYSALIS_10D_NATIVE32 \
 ORIGINAL_PHYSALIS_10J_ACTUAL32_NEW \
 ORIGINAL_PHYSALIS_10K_LOCAL32_NEW
```

The default is one independent Slurm array, 5 cases x 32 CPUs (one Python process with 32 BLAS threads each), no dependency, no account/qos/partition. It uses 30 local steps per window and Q48. No new MPI CFD run. The existing Stage10J capture is an input dependency already satisfied, not a scheduler dependency. Output path must not exist. Optional `K10_Q=64` or `K10_STEPS=...` environment variables; longer continuation is NOT recommended as a substitute for actual history.
The five array indices are K3 (hybrid), K4 (weak), K5 (native pressure companion), K8 (pressure+physical weak continuity), K9 (K8 with relaxed E5 transition).

For a single independent variant, export the same paths and use a one-element array, or use `salloc` with 32 CPUs and invoke `Stage10K.py` directly. See options:
```
python3 Stage10K/Stage10K.py --help
```
Additional locally evaluated controls: K1 frozen, K2 BDF-only, K6 BASE map, K7 relaxed E5. They are not submitted by default.
Collect output:
```
tar -czf NEKPHYSALIS_STAGE10K_RESULTS.tar.gz ORIGINAL_PHYSALIS_10K_LOCAL32_NEW
```

## Promotion and next work

Do not promote any K case to full CFD. The K4 weak formulation and K8 native-pressure/physical-weak-continuity formulation fail even with Q48. BDF recoupling causes velocity/continuity deterioration; reducing the E5 startup impulse does not eliminate it. The 24-row native pressure/physical continuity constraint is not sufficient.
Next formulate the same coupled equation with (1) actual native dealiased CONVOP response, (2) an interface-consistent physical momentum/continuity discretization and pressure stabilization in the same test space, (3) a global time integrator updating all histories and coefficients. Reuse current capture, do not make another full capture unless a missing native quantity genuinely requires it. Validate independent manufactured forcing, exact native operator actions, then actual short MPI time integration before global Re100 and p-convergence. Production baseline remains 9R.
