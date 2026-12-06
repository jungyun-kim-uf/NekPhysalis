Stage10D: 28 native OPDIV/CDTP probes + gated local frozen coefficient feedback.
All HPC jobs default account/QoS/partition, one node, 32 MPI tasks. No ccmt.
No time integration: numSteps=1 is a guard; probe exits before crespsp.
Existing 9R geometry, masks, source, Lamb solution, scalar products preserved.
Uses NumPy/SciPy. No new Python packages beyond earlier stages.

Run:
  python3 Stage10D/Stage10D.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_10D_NATIVE32
  python3 Stage10D/Stage10D.py check --out ORIGINAL_PHYSALIS_10D_NATIVE32
  bash Stage10D/submit_Stage10D.sh ORIGINAL_PHYSALIS_10D_NATIVE32
  cat ORIGINAL_PHYSALIS_10D_NATIVE32/P8_D_NATIVE/TD_COMPLETE
  python3 Stage10D/Stage10D.py analyze --out ORIGINAL_PHYSALIS_10D_NATIVE32
  python3 Stage10D/Stage10D.py collect --out ORIGINAL_PHYSALIS_10D_NATIVE32 --archive NEKPHYSALIS_STAGE10D_RESULTS.tar.gz

Expected: 28 divergence probes complete; 32 rank files, 18144 rows, 22 columns.
Row order (zero-based columns):
0 mode, 1 element ID, 2 i, 3 j, 4 z, 5 r, 6 local mass,
7 assembled inverse mass, 8 vmult, 9 axial velocity mask, 10 radial mask,
11 pressure mask, 12 uz, 13 ur, 14 p, 15 local OPDIV,
16 assembled OPDIV, 17 local CDTP sum, 18 assembled CDTP sum,
19 axis omask, 20 baxm1, 21 union pressure cage mask.
28 probes: BASE and REG for 10 scaled unit modes (100*e_i), classical and HN5,
actual 9R t=.4/.8 fields, axial-linear and radial-linear controls.
The regular model is a control, not a new optimized formulation.
Inputs tapered only outside 5a to 6a, far outside the 8-element sampled patch.
Artificial patch outer rows excluded from native assembled comparisons.
Expected linear controls: OPDIV/mass = 200 and 400 s^-1.
Independent physical Green identity includes sphere outward fluid normal -e_R.
Matrix gate requires 1e-8 relative action, linear control, physical Green error.
The frozen local inverse response is conditional on matrix gate PASS.
It holds pressure/momentum RHS fixed, uses a fixed pressure-cage mean,
local outer zero perturbation, BDF2 Helmholtz. Its 10x10 coefficient response
is NOT the full nonlinear coupled Jacobian or stability proof.
No optimized map or production correction implemented. That follows after
actual native verification and then manufactured/full nonlinear validation.
If matrix gate fails, still collect audit and raw records, do not modify core.
If MPI fails, collect logs with same command; never overwrite output directory.

Validation performed: actual 9R archive input and binary verification; generated
176904 nodal rows; input checksum 167 entries; Fortran set.usr and plan4.f
object compilation with archived includes (local PARALLEL.default for test);
synthetic row analyzer test using real 9R binary fields and independent matrices.
Not linked or run with actual MPI; actual native records must be acquired on HPC.
SYNTHETIC_analyzer_test.json is explicitly a software test, NOT MPI evidence.
