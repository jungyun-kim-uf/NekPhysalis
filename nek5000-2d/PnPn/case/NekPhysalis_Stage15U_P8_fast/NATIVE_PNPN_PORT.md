# Native PNPN port: engineering constraints from the actual source

Status: design / source review only. This package is the existing continuous P8/P6
Stage15U research operator, not a Nek5000 PNPN executable. Do not create a fake
set.usr or a set.par that is not actually used.

## Verified source anchors

The user-supplied `NekPhysalis_BACKEND_20261206_110628.tar.gz` includes `source/core`.
`source/core/drive2.f:708-735` dispatches `ifsplit` to `plan4`, and the old
`physalis_pre_plan3_hook` / `physalis_post_plan3_hook` are only on the plan3 branch.
Merely setting `lx2=lx1` would bypass those hooks.
`source/core/plan4.f:41-91` computes explicit `makef` / `sumab` contributions,
calls `lagvel`, `crespsp`, `hsolve('PRES',...)`, `ortho`, `cresvsp`, `ophinv`.
`source/core/navier1.f:258-292` implements the pressure Schur action `cdabdtp`
using `opgradt`, `ophinv` or `opbinv`, and `opdiv`. The native PNPN path uses
equal velocity/pressure approximation spaces and a different splitting.

Stage15U's `src/stage14_tensor.f90` instead has a continuous mixed P8/P6 exterior
weak form, overintegrated tensor quadrature, stress/grad-div, axis terms, and
analytical-port coupling. Its patch/exterior trial and test maps T and S are
not interchangeable. Native PLAN4 is not an exact replacement of that operator.

## Mathematically safe port sequence

1. Express the coupled linearized BDF2 residual in blocks:
   J_pp x + J_pe e = f_p
   J_ep x + J_ee e = f_e.
   Here x is the analytical/enriched patch representation, e is the exterior
   velocity/pressure representation; port trial/test maps and multiplicity
   weights are retained.
2. First use the native elliptic machinery only as a right preconditioner
   for the unchanged discrete action, after mapping spaces, quadrature,
   masks and scaling and checking nullspaces. This preserves the actual
   coupled residual. Never call a native pressure solve on the P6 continuous
   fixture as if it were Nek5000's discontinuous pressure grid.
3. Define a genuinely PNPN-compatible analytical patch and exterior trial/test
   spaces. Rebuild mass, stress, pressure-divergence, scalar-product extraction,
   port reaction and history operators from the same new discrete spaces.
   Validate constant pressure nullspace/gauge and global divergence balance.
4. Couple local patch reaction through the global pressure/velocity solve
   (iterative Schur or mathematically consistent split); compare to monolithic
   oracle at identical PNPN resolution. Do not overwrite velocity after
   `plan4` or project surface errors away.
5. On an accepted time level, transfer the **actual composite** physical
   history to BDF/EXT, and evaluate wall velocity, pressure, traction, drag
   and raw A-Z probes. Validate global flux and volume L2; dimensional units
   and a common pressure gauge are mandatory.
6. Benchmark native P8 against BF and the current accuracy oracle, and
   against U20 with matched mesh, dt, hardware, ranks, time and output cost.
   Then generate P3,5,6,8,10,12,14,16,18,20,22,24 case directories with
   genuine `set.usr`, `set.par`, `set.box`, `SIZE`, `set.slurm`, `makenek`,
   `prepare_mesh.sh`. 32 ranks for P<=12, 64 for P>=14; 4 days each;
   target CFL=0.15, desired 0.1--0.2, physical end time 0.8 s.
   Different dt across P needs temporal-error sensitivity before interpreting
   spatial convergence.

The existing U20 Git branch/source is not present under that name in the
source-only backend archive; a verified U20 snapshot is still needed for a
matched comparison and concrete legacy-interface reuse. The historical
PNPN-2 2-hour runtime is user-reported, not a measured same-condition benchmark.

References:
- https://nek5000.github.io/NekDoc/theory.html
- https://github.com/Nek5000/Nek5000/blob/master/core/plan4.f
- https://github.com/Nek5000/Nek5000/blob/master/core/navier1.f
- https://groups.google.com/g/nek5000/c/tE6scMiM5E4
