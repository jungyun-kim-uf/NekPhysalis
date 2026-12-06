Stage10B — actual PLAN4 signed RHS audit, NekPhysalis 9R
======================================================
No changes to physical equations, velocity/pressure masks, analytical
Lamb solution, QE16 extraction, beta, or production field values.
Diagnostic calls are inserted into archived private navier1.f and plan4.f;
set.usr receives appended routines. Original equations can be recovered
exactly by removing these calls. The extra calls use separate work arrays,
and assert live RHS, pressure, velocity, pressure mask and BFX/BFY unchanged.
The diagnostic uses the fixed constant rho=1, nu=1e-4, axisymmetric
PNPN 9R case only. It is not a generic Nek5000 patch.

Resource policy:
  --smoke: 10 steps, ccmt account and QoS, 8 MPI tasks (one node).
  default: 40000 steps, 32 tasks, default account/QoS/partition (one node).
  No explicit partition, no new .par keys, no restart.
Original 9R and any running cases are read-only. Fresh output root required.
A full baseline replay is necessary to observe actual AB/BDF histories at
mature times; ordinary 9R checkpoints do not store all those histories.

Commands from the existing run root:
  unzip -n Stage10B.zip
  python3 Stage10B/Stage10B.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_10B_SMOKE_CCMT8 --smoke
  bash Stage10B/submit_Stage10B.sh ORIGINAL_PHYSALIS_10B_SMOKE_CCMT8
  python3 Stage10B/Stage10B.py analyze --out ORIGINAL_PHYSALIS_10B_SMOKE_CCMT8
After successful smoke:
  python3 Stage10B/Stage10B.py prepare --previous ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_10B_RHS_FULL32
  bash Stage10B/submit_Stage10B.sh ORIGINAL_PHYSALIS_10B_RHS_FULL32
  python3 Stage10B/Stage10B.py analyze --out ORIGINAL_PHYSALIS_10B_RHS_FULL32
  python3 Stage10B/Stage10B.py collect --out ORIGINAL_PHYSALIS_10B_RHS_FULL32 --archive NEKPHYSALIS_STAGE10B_RESULTS.tar.gz
Check completion markers in P8_B_RHS_AUDIT:
  QH_COMPLETE: 10 8 (smoke) or 40000 32 (full)
  TB_COMPLETE: Stage10B diagnostics complete
On failure, collect the incomplete root with the same collect command and
a distinct archive name; do not resubmit the existing case.

The collection defaults to excluding large set0.f* fields. All local
raw nodal rows and source inputs are included. Add --with-fields to include
new global checkpoints for independent global field audit.

Sample steps:
  1,2,3,10,100,1000,2500,5000,10000,20000,30000,40000.
Every sample stores 648 element-local rows on IDs
71,72,73,74,231,232,233,234, and 15 signed residual columns both local
and globally assembled. Shared rows must not be summed twice.
Raw row fields (52):
 step,eid,i,j,time,z,r,bm1,binvm1,vmult,pmask_during_solve,v1mask,v2mask,
 p_lift,uz_extrap,ur_extrap,uz_before,ur_before,qtl,p_after,uz_after,ur_after,
 15 local terms,15 globally assembled terms.
Columns for each set of 15 (same order):
 minus_L_lift,user_current,preconv_other,convection_current,postconv_other,
 AB_history,BDF_history,post_BDF,negative_visc_curlcurl,visc_remainder,
 actual_volume,QTL_mass,external_face,ORTHO,actual_increment_rhs.
The negative sign of the viscous contribution is exactly the one in crespsp.
AB history is all lagged explicit sources; do not automatically label it
pure convection. BDF_history is measured by actual makebdf snapshot
difference. Visc remainder includes QTL gradient and any non-curlcurl
viscous contributions. Actual increment RHS includes pressure lift;
actual pressure equation source is actual_increment_rhs - minus_L_lift.

History (29 columns) labels defined by HIST_COLS in Stage10B.py:
 step,time,BD1,AB1,AB2,AB3,volume_closure_max,volume_scale,RHS_closure_max,
 RHS_scale,QTL_max,density_error,viscosity_error,15 global free mass-dual
 norms,live_array_guard. Closure max threshold max(1e-13,5e-11*scale).
Live-array guard must be exactly zero.
Analyzer: unique-node free patch rows, signed local inverse pressure
response and modal decomposition, physical/full/native source controls,
comparison of actual BDF history with independently reconstructed leading
implicit-current weak BDF term. The latter is a diagnostic, not an actual
history reconstruction. Local inverse solve uses actual final fixed values
including artificial outer patch boundary. It is not a new global CFD
solution. Source attribution gate uses 1e-4 Pa pressure replay tolerance;
this is a research criterion, not a Nek5000 solver tolerance.

Included evidence:
 Stage10A_HPC_verified.json: actual supplied HPC audit re-evaluated fields.
 Stage10B_offline_source_controls.json: actual mature fields, independent
 native operator and continuum source over different integration domains.
 Stage10B_offline_bdf_hypothesis.json: inferred Kp and leading current BDF
 term from actual checkpoints; NOT recorded actual AB/BDF history.
 Stage10B_preflight.json: real input generation, source diff verification,
 gfortran object compilation and synthetic analyzer test results.
 New MPI link/runtime has not been tested locally. Use the 10-step smoke
 before spending a full allocation. The actual code never subtracts a
 pressure-source term or adds artificial forcing.
