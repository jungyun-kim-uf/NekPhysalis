# NekPhysalis final verification & validation checklist

**Scope:** APS research = U20 cage-based NekPhysalis. Develop from U20, not U11. Goal 1: actual raw SEM no-slip/no-penetration at s=a through Original Physalis coupling. Goal 2: velocity AND gauge-free pressure p-convergence in physical fluid. Other items are mandatory preservation/validation gates, not separate development objectives. After resolving the two issues, repeat APS h, P, U/P cage, q/a, HN, GL parameter selection with velocity and pressure as primary metrics; Cd is secondary. Initial h/a=1, Uout-S1/Pin-S1, q/a=1.14, HN3, GL48 are baseline settings, not permanent constraints.

## 0. Configuration and provenance
- [ ] Preserve original U20 source/inputs; independent candidate directories, immutable source SHA and input SHA256; record actual build, solver, ranks, parameters and timestamps.
- [ ] Preserve Original Physalis: live actual velocity/pressure scalar products, Lamb solution, analytical cage feedback, force/torque; uniform background mesh and native Nek5000 PN/PN-2 initially; no independent numerical wall constraints, IBM forcing, enrichment, or post-solve overwrite.
- [ ] Match geometry, Re, domain, BC, initial condition, physical time, pressure gauge, sampling coordinates and normalization; verify BF spatial and temporal uncertainty below intended error gates.
- [ ] Separate native velocity, native pressure, output pressure interpolant, Lamb analytical field and fictitious interior; validate GLJ/GLL mapping and quadrature.

## 1. Particle surface accuracy (raw SEM, true s=a)
- [ ] Signed normal and tangential velocity distributions approximately zero.
- [ ] Normal penetration RMS/Uinf <= 1e-4.
- [ ] Tangential slip RMS/Uinf <= 1e-4.
- [ ] Sampled maximum absolute normal velocity/Uinf <= 1e-3.
- [ ] Sampled maximum absolute tangential velocity/Uinf <= 1e-3.
- [ ] Surface physical L2 norms, angle distributions, pole/element-interface limits; independent dense quadrature refinement and sampled maxima stability.
- [ ] Signed net and absolute leakage flux (dimensional and normalized by 4*pi*a^2*Uinf); distinguish raw SEM trace from physical Lamb wall flux. No cancellation-based pass.

## 2. Surface quantities — independent BF comparison
- [ ] Gauge-free surface pressure distribution; relative weighted L2 <= 1%.
- [ ] Surface shear stress distribution; normal and tangential traction distributions; total traction relative weighted L2 <= 1%.
- [ ] Report separate shear and traction component errors; do not infer accuracy from total Cd; compare fluid-side derivatives; common gauge/normal convention.
- [ ] Report raw SEM and analytical Lamb quantities separately, including consistent coefficient phase.

## 3. Fluid domain accuracy — independent BF comparison
- [ ] Axial and radial velocity fields, gauge-free pressure field, common physical points (including wake).
- [ ] Exterior (s/a>=2) relative vector velocity L2 <= 0.1%; near-wall (1<s/a<=1.14) <= 0.5%; report overlap, entire domain and wake separately. Freeze region definitions before candidate comparisons.
- [ ] Relative pressure L2 in each region with common volume-weighted gauge; report pressure error and convergence. No new volume pressure cutoff assumed.
- [ ] Physical strong divergence and weak discrete residual distinguished; physical mass balance, net/absolute wall flux, outer flux, momentum balance; no degradation hidden by masks or cancellation.
- [ ] Axisymmetric volume weights 2*pi*r dr dz and surface weights 2*pi*a^2 d(cos theta); quadrature/point-location convergence. Report uncovered points, never silently drop them.

## 4. Hydrodynamic forces
- [ ] Total Cd, pressure Cd, viscous Cd; signed forces and conventions; independent BF comparison.
- [ ] Lamb force vs actual raw numerical surface stress integration, and independent CV momentum balance including transient accumulation where required; report disagreement rather than enforce equality.
- [ ] Torque (zero by axisymmetric no-swirl symmetry; general 3D/moving cases deferred).

## 5. Spectral convergence
- [ ] P = 3,5,6,8,10,12,14,16,18,20,22,24 (degree, not node count); native pressure degree P-2 initially.
- [ ] Fixed h, HN, q/a, cage rule, quadrature, dt, solver tolerance; log actual cage geometry changes with P.
- [ ] Surface raw velocity, near-wall/exterior/whole-fluid velocity AND pressure L2 against independent BF at matched coordinates/time.
- [ ] Distinguish monotonic error reduction from exponential convergence; fit resolved regime vs algebraic/plateau; independently control temporal, harmonic, sampling, geometry, quadrature, solver and BF reference errors.
- [ ] Parameter re-optimization only after core problems solved; controlled sensitivity tests for diagnosis are allowed.

## 6. Efficiency, robustness and reproducibility
- [ ] Compare wall-clock per step, total CPU-hours, iterations, memory, MPI scalability at matched numerical conditions against U20; no silent physics/tolerance changes.
- [ ] Stable actual nonlinear trajectory, not only frozen replay or manufactured tests; no promotion of failed candidates.
- [ ] Initial stationary Re100; final Re1/10/100 and generality checks; moving/multiparticle/3D not claimed by 2D results.
- [ ] Final checklist completed on validated configuration; record all lower-P failures and convergence history, not just final metrics.

Sources: U20 GitHub main commit 238b947e15d144fbf0eae413d97a657f36bcdbcc, `nek5000-2d/PnPn-2/verification/U20_spectral_convergence`, `verification/postprocessing/BASELINE_FINAL`; 2026APS_v02.pptx; Zhang & Prosperetti (2005), doi:10.1016/j.jcp.2005.04.009; Gudmundsson & Prosperetti (2013), doi:10.1016/j.jcp.2012.08.049; Sierakowski & Prosperetti (2016), doi:10.1016/j.jcp.2015.12.057; https://nek5000.github.io/NekDoc/ . Thresholds from user agreement, not literature-prescribed universal standards.
