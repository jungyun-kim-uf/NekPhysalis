# TrackD05 Case E — cage elements, fixed sphere Re=100

Seven full-run experimental cases. Direct submission; no new quadrature
comparison, runtime acceptance condition, penalty, forcing, or artificial
interior velocity is added. Original A/B/C/D/A2-D2/A3-D3 decks are untouched.

## Cases and parameters

See cases.csv. Same domain z/a=[-10,10], r/a=[0,10], v/O/A/v BC,
a=0.005 cm, Uinf=1 cm/s, rho=1, mu=1e-4, Re=100, N=4 Lamb modes,
beta, BDF2, pressure tolerance 1e-6 and velocity tolerance 1e-8.
P=6 h/a=.5,.25,.125; P=3,6,9,12,15 at h/a=.25 (shared P6 once).
r2 dt (estimated CFL 0.14-0.18 with converged Re=100 coefficients):
h050_P6 1e-6, h025_P3 8e-6, h025_P6 2e-6, h025_P9 1e-6, h025_P12 6.25e-7,
h025_P15 4e-7, h0125_P6 3.125e-6. Final time 1 for all cases. Five regular
field checkpoints (t=0.2,0.4,0.6,0.8,1.0); r3 restores two adjacent dta
outputs (see r3 notes below). Ranks and walltime unchanged (32 MPI 72 h; P12/P15 64 MPI 96 h).

h/a=1 is NOT included. Two closed-box cage elements contain the singular
particle center; evaluating the unregularized Lamb solution there is not
defined. No clipping or substitute field is used.

## Implementation

Parent: archived fixed-domain TrackD05 B (PIN, free interior) set.usr and
CORE_PIN; exact r1 A3-D3 mesh/SIZE/par/Slurm resource decks. The newly
implemented case_e_build uses the exact min/max distance of the rectangular
element from the center, including tangent contact at a 1e-10 geometry
tolerance. A real marker is gathered by dsop MXA for all shared velocity
nodes; every copy of a cage edge/corner is constrained. Pressure masks are
element-local; all native GL/GJ pressure DOFs of the selected elements are
caged. Geometric inside masks are retained only for classification,
core_d_interior_flag()=0. Case selector=4; existing mode 1008 enables the
existing native pressure/velocity projector paths, not the old graph cage
builder. Existing gauge-neutral pressure lift and the same direct Lamb
evaluators (all selected nodes, inside/outside) are retained. Axis radial
velocity uses the original limiting treatment.

The chosen sampling radius is q/a=smax/a+0.25(h/a)/P, outside all cage
elements. GL64 per uniform-mesh intersection panel (theta rule with
sin(theta) weights), one production quadrature only. Existing N=4
coefficient equations, mappr and live update/relaxation remain unchanged.
Control-volume force diagnostic stays fixed at q/a=1.5 as in A3-D3 r1.
No claim of actual flow quadrature convergence or spectral convergence.

### Necessary pressure compatibility treatment

The cage elements disconnect the non-cage interior and exterior velocity
spaces. The interior free pressure has a constant null mode. The outer
outflow has an open velocity boundary and is not assigned an extra gauge.
The original PIN stage23_pressure_project masks cage pressure rows; the
same F mask in CDABDTP and INCOMPRN is unchanged.

The interior pressure increment uses a zero mass-weighted mean
representative (case_e_pressure_gauge in GMRES preconditioned vectors and
final solution). A nonzero net flux of the prescribed polynomial velocity
on this closed discrete boundary cannot be corrected with F=0 there.
case_e_rhs_compatible removes ONLY the unsolvable interior constant
component b <- b - M_p 1 (1^T b)/(1^T M_p 1) before GMRES. This is a
mass-inverse-norm compatibility projection, not an additional physical
Dirichlet condition. If the component is nonzero the original D u=0
equation is not satisfied there. No velocity modification is performed.
The removed component is recorded in case_e_flux_compatibility.dat:
step, time, sum of original weak pressure RHS, interior volume, minus
removed mean RHS / volume (dimensional mean divergence, for zero usrdiv).
case_e_null_action.dat logs the actual projected Schur action on the
interior constant. No new runtime threshold. The raw native divergence
is evaluated directly on the final velocity and is NEVER mean-subtracted.
Pressure cage targets remain the original gauge-neutral Lamb pressure
shape; no independent absolute pressure reference is added.

### Validation status

STATIC_CHECKS.txt: independent geometry and connectivity, GL quadrature
identities, manufactured rectangular axisymmetric divergence constant
null defect and small-system rank, compatibility projection, input
hashes and launch scripts. The manufactured operator is not the actual
Nek5000 operator. Compiler missing in execution environment; native build,
run, pressure convergence and physical accuracy not verified. Suggest
starting with h025_P6_E, then the other six if the native log is healthy.
No smoke gate; all configured cases are full-run decks.

## HiPerGator

    sha256sum -c --quiet SHA256SUMS.txt
    bash submit_all.sh --dry-run
    python3 submit_cases.py one h025_P6_E
    # or submit all seven directly
    bash submit_all.sh

Separate: bash submit_h.sh or bash submit_p.sh
Shared P6 job is submitted only once; submission marker avoids duplicates.
No explicit account, partition or QoS. Existing NEK_BASE override supported.

## Results

    python3 postprocess.py --strong-residual
    python3 postprocess_gll.py
    python3 plot_refinement.py
    bash collect_results.sh

Optional --baseline on plot_refinement.py for each earlier summary CSV;
same physical RMS metrics. Surface errors evaluated on true sphere from
raw SEM field, not exact Lamb field. Native GL/GJ D u / mass metrics
include 13 regions, including retained, excluded, cage elements and
disconnected free interior/exterior. Strong GLL/GLJ divergence and
momentum reported separately in gll_momentum.csv, with axis rejection
counts and whole cage vs exterior cage. Strong BDF2 pointwise momentum
is not the original unmasked discrete momentum operator residual.
Postprocessing does not claim steady state merely from t=1 completion.
Default collection small diagnostics; optional --group h025_P6 or
--endpoint h025_P6_E, endpoint contains raw fields and is larger.

Sources: actual archived TrackD05 PIN B solver, A3-D3 r1 package, project
Nek5000 Reference Library (Galerkin Methods for Incompressible Flow
Simulation, pp.225–242), GitHub latest retrieved commit
e9d097a174f16a929122d15bcdbeecceba16c903 (no repository edits).
Gudmundsson & Prosperetti (2013), DOI 10.1016/j.jcp.2012.08.049.

## r1 changes (2026-12-23)

The original deck diverged in the first 5-12 steps (local 4-rank runs of
h050_P6 and h025_P6). Two causes, two fixes; the Physalis equations, the cage
definition, the sampling radius and all masks are unchanged.

1. Lamb coefficient update (s35ad_axisym8_update, all cases):
   - istep=0: the extraction from the Stokes initial field is committed with
     blend=1. Before, it was relaxed from zero (cage = 1% of Stokes), which
     made an impulsive change over the whole cage region at step 1.
   - istep=1,2: no update (blend=0). These steps' pressure carries the
     O(1/dt) start-up projection of the Stokes field onto the outer BCs.
   - blend=min(beta, 1e-3*dt/1e-5). The pressure at q responds to a change
     of the full-element velocity cage with an O(1/dt) term (measured gain
     about -500 at dt=1e-5, h050); beta=0.01 is above the stability limit,
     so raw coefficients flipped sign and grew ~5x per step. The relaxation
     time stays ~1000 steps at dt=1e-5 (t~0.01).
2. dt (P9/P12/P15): the free interior is a closed cavity driven by the Lamb
   velocity at the cage nodes. With the converged Re=100 Core C coefficients,
   the cage-node CFL at dt=1e-5 is P3 0.22, P6 0.71, P9 1.5, P12 2.6, P15 4.0
   (h0125_P6 0.46). dt is reduced so it stays <= ~0.75 (r1); r2 lowers it to 0.1-0.2.

Local checks (4 ranks): h025_P6 with converged coefficients frozen ran 590
steps stable (CFL 0.71, interior |u|~6); patched h025_P6 ran 500+ steps and
h025_P9 40 steps stable; patched h050_P6 ran 1000 steps.

KNOWN ISSUE h050_P6: the cage reaches s=0.5a, where the converged Lamb
velocity is |u|~30. With converged coefficients frozen the 2 interior
elements blow up even at dt=1.5e-6. Not fixed in r1.

## r3 — diagnostics only (supersedes r2 output/validation notes above)

The seven r2 numerical inputs (set.par, SIZE, STAGE12, set.box),
all of CORE_PIN, Lamb update/relaxation, masks, geometry, initial conditions,
sampling and resources are unchanged byte-for-byte. The only set.usr changes
are restoring the original two adjacent dta files and adding a final-only
native diagnostic call and routine. There are five regular checkpoints plus
two adjacent diagnostic files at steps nsteps-2 and nsteps-1. These are
necessary for independent GLL strong BDF2 evaluation; no dense history
is saved. Default collection contains summary CSVs, not raw fields.

Native final-output momentum:
  r = M_assembled^(-1) assemble[ H(u^n) - D^T p^n - B^n ]
where H uses SET HLM with intype=-1, OPHX includes the actual axisymmetric
vector weak Laplacian and BDF leading mass; OPGRADT evaluates the native
GL/GJ pressure transpose divergence; B^n is the existing BFX/BFY formed by
MAKEF (MAKEBDF, MAKEABF, convection, forcing) and BCNEUTR for the step.
No recomputation of history or pressure projection, no mask before/after
assembly. OPDSSUM assembles shared nodes; BINVM1 is the inverse assembled
velocity mass. Report the final USERCHK field, not the intermediate predictor.
This tests the full final discrete momentum balance, not a pointwise PDE
and not the intermediate Helmholtz linear-solver residual. A pressure gauge
or constraint reaction can be visible in the unmasked norm. Strong BDF2
postprocessing uses the three exported physical fields; it is independently
computed and not labeled as the native BDF/EXT residual.

native_momentum.csv: regional RMS/Linf in units mu U/a^2. The quadrature
uses BM1 element-local weights and assembled nodal residuals; counts are
element copies. Both components (including constrained/axis/boundary
reactions) enter the unmasked norm. A separately labeled free-component
norm uses the same assembled residual, retaining each physical-BC-free and
non-cage component; its denominator is the BM1 weight of nodes with at
least one free component. The free norm is not a replacement for unmasked
Rm. Cage-elements include tangencies; cut-elements are strict crossings.
free_interior/exterior denote elemental zones, not a claim that shared
edge nodes there are free. A negative sentinel means unavailable/invalid,
not zero; the invalid count is reported. native_momentum_time.dat records
the native step, time, dt, BDF and extrapolation coefficients. No accuracy
threshold or new solver acceptance criterion is added.

Commands: bash submit_all.sh (7 full runs); bash submit_all.sh --max-p 9
(5 lower-P full runs). bash postprocess_all.sh performs both independent
diagnostics and generates regional figures; bash collect_results.sh
retains small diagnostic outputs. Optional --endpoint CASE includes
the first, last and two adjacent field files.

Limitations: no native compiler/linked Nek runtime available for r3 in
this environment. Only static/dry-run verification is claimed. The r1
local execution evidence above is inherited, not r3 execution.
h/a=.5 remains at risk; high-P walltime feasibility remains unverified.
