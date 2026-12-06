# Stage11B–11E: local research results, not a global CFD package

All physical solves use actual 9R t=0.4 boundary data, except explicitly labelled BF_ORACLE diagnostics and independent Stokes tests. BF is otherwise only a validation reference. The verified baseline root is ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL, containing its original case, manifest, checkpoints and BF NPZ. Do not modify the baseline.

## What was computed
- strong_11B.py: constrained strong residual experiments; rejected.
- annulus_11C.py: independent radial/angular steady Navier–Stokes BVP with original Lamb homogeneous modes and particular contribution. BF_ORACLE demonstrates sensitivity to boundary data, not production feedback.
- dtn_11D.py: two-way cut-interface local prototypes; rejected. Fixed shifted enrichment was tested, not live enrichment.
- overlap_11E.py: two-way element-face overlapping Schwarz, 30 full outer elements, two removed particle-cut elements, P8 velocity and continuous or element-local P6 pressure, HN16 inner radial NS solver. Actual inner wall no-slip is an imposed BVP boundary condition. No raw background SEM exists inside the hole. The outer shell scalar-product calculation is independent of the inner coefficient solve; not an exact original Physalis closure.
- validation/: actual report.json and saved arrays from each run. Reports from intermediate code versions retain their original names/diagnostics; not all earlier runs have the final diagnostic fields. 11c65 includes an unsuccessful R=2 Picard attempt; do not interpret it as a converged solution. Later homotopy runs supersede it.

## Reproduce (optional)
Already solved locally; no requirement to repeat on HPC.
```
BASE="$PWD/ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL"
bash Stage11B/submit_32.sh "$BASE" ORIGINAL_PHYSALIS_11E_DG32_NEW dg
```
For continuous P6 use a different new output root and `continuous`. Each invocation submits one independent 32-core job; no arrays/dependencies or explicit account/QOS/partition. Requires numpy/scipy/threadpoolctl. Local calculations used four BLAS threads. No native Nek MPI or BDF/AB time integration is implemented. Actual global CFD, dense/moving-particle support, p-convergence, and runtime efficiency remain unverified.

## Gates
validation/decision.json contains pressure/traction/near-wall checks and additional overlap diagnostics. Local patch exterior error is NOT the original global exterior metric. A 1e-8 coefficient matching check is a conservative diagnostic for the original closure, not a published tolerance. Passing inner wall errors does not satisfy the old raw-SEM-wall criterion. Neither 11E variant is production-ready.

The historical key `inner_outer_matching_relative` in annulus metrics is an inner radial continuation check, NOT outer SEM matching. Use `overlap.actual_SEM_coefficient_vs_inner_relative` and `outer_sphere.actual_SEM_coefficient_vs_inner_relative` for actual independent outer extraction. All pressure and traction jumps quoted are gauge-free.

## Next native integration
NekNek overlapping grids offer an implementation reference for interface data exchange and time iteration. These Python prototypes are not a drop-in NekNek session. Native element-hole mesh, boundary flux treatment, modal inner time history, coupled time advancement, and verification are required before a production CFD job.
