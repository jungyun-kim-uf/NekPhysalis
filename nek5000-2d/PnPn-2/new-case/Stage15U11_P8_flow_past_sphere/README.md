# Stage15U11 — P8 conforming end-time continuation

## Research decision and provenance
U10R Job 54527849 completed 3000 steps from the original verified step 1000.
Its strict per-step maximum pressure replica defect was 2.846030702774449e-19,
velocity defect 1.3010426069826053e-18, and both masked defects zero.
The read-only diagnostic of raw checkpoint 4000 reported pressure absolute
replica defect 1.2197274440461925e-19 vs original U9 1.5398700058122383e-9.
U10R mean timestep cost was 0.4110935112326663 s; SLURM COMPLETED 00:21:54.
Do not reuse the failed U9 checkpoint. U11 resumes ONLY the exact accepted
U10R checkpoint and advances 4001–40000 in one solver session. Predictor and
Krylov history are rebuilt on restart; the BDF2 physical history is replayed
from 3998, 3999, 4000. This is not a fresh start or independently BF-validated
solution. The physical target and U10R conforming Krylov solver are unchanged.
Continuous P8/P6, HN8, Q14, eta=4, U6400, Re100, dt=2e-5, 32 MPI ranks.
Native Nek5000 host/XXT and exterior XUP output are retained; this is not a
native PN/PN time integrator or full composite volume output.

Actual HPC source provenance: `tests/u10r_executed_src.sha256`. Only
`solver_session.f90` (allowed window) and `full_p8.f90` (startup XUP audit and
output schedule) differ. See `tests/u11_source_changes.diff`. The actual U10R
report, checkpoint diagnostic, performance history, and step4000 XUP are
included. GitHub main verified 8b3895e6d4c23b734cf85f8b0e770e705a76ad5c;
no repository writes. Theory: Project Nek5000_Reference_Library.pdf pp.225–226,
Fischer, Galerkin Methods for Incompressible Flow Simulation (BDF time stepping).

## HPC inputs and execution
Required existing Stage15ST original data and fixture manifests, Stage14Q_MPI_trajectory_gate
original binaries, GSLIB, and four hash-pinned FAST helper files. Resolver uses
existing inputs only and rejects ambiguity. Preserve the original directories.

**Required original U10R Job 54527849**:
`$CASE_ROOT/Stage15U10R_P8_flow_past_sphere/benchmark_54527849/compact`,
with RUN_OK, all 96 raw checkpoint files for 3998,3999,4000, and parent
u10r_report.json. The exact recorded SHA256 of every one of the 96 raw files is
included in `tools/u10r_restart_SHA256SUMS.txt`; the raw files themselves are
not in the uploaded results archive, and cannot be reconstructed from XUP.
If moved, set `U11_CHECKPOINT_DIR` to the actual compact directory. Old
CHECKPOINT_DIR is ignored at submission to prevent accidental U9 restart.

```bash
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-stage1-Temporal_constraint_preservation
unzip -n Stage15U11_P8_flow_past_sphere.zip
cd Stage15U11_P8_flow_past_sphere
sha256sum -c SOURCE_SHA256SUMS.txt
bash submit_checked.sh
```
32 ranks; default allocation 24h, no account/QOS/partition specified. The U10R
average extrapolates to 4.11h of timestep work for 36000 steps; actual timing
is unknown. Do not rerun in an already-built case. Python3/numpy must be
available on the compute node. Existing HiPerGator gcc/14.2.0 and openmpi/5.0.10
modules required as in U10R.

## Gates and output
- Login/compute-node preflight pins original U10R report and 96 hashes; fixture
  manifests and FAST helper SHA256 are unchanged. Fortran read-only strict
  trial-space gate and original BDF2 replay (global <=1e-11, patch <=1e-8)
  run before any continuation. A collective restart XUP output is compared
  against actual U10R step4000 before advancing; no state overwrite.
- Same U10R per-step trial audit <=1e-12 and zero nonfinite flag. Same
  increment rtol=1e-10, original true global and patch residual and physical
  surface gates, coefficient closure and exterior CFL<=0.2. Failure aborts.
- Surface quadrature every 100 steps; strong exterior divergence at restart
  and 10000/20000/30000/40000. No fabricated BF acceptance or divergence gate.
- Checkpoint triples 4998–5000, ..., 39998–40000. At final audit all 108 states
  receive existing layout/patch and independent shared/mask readback tests;
  output full checkpoint manifest only after successful checks. Preserve raw
  checkpoint files on HPC. `RUN_OK` only after all final validations.
- Final four native XUP files at 10000/20000/30000/40000 (0.2/0.4/0.6/0.8 s),
  6382 exterior elements; restart diagnostic renamed separately after successful
  validation. Solver raw output is checked against actual native XUP at each
  milestone. These are not restart checkpoints or full composite fields.
- Clean progress shows actual Coupled FGMRES, surface and trial audit records.
  Do not interpret as split native Nek Hmholtz solver.

```bash
squeue -u "$USER"
tail -f slurm_JOBID.log
# After completion or failure:
bash collect_results.sh JOBID
```
Send `U11_FLOW_PAST_SPHERE_JOBID.tar.gz` and `.sha256`. Collection retains
actual field/trajectory, performance, strict disk diagnostics and accounting,
but excludes large raw binary checkpoints and raw field copies.

## Local testing limitations
Serial-interface compilation of all solver modules and host driver passed;
actual MPI field wrapper/link and end-time CFD not run locally. See
`tests/u11_local_tests.log`. The actual U10R trajectory was re-read for all
3003 strict trial records, actual step4000 XUP and divergence verified,
synthetic malformed record and wrong checkpoint hash rejection tested.
The original raw 96 checkpoint payloads are absent locally; their hashes
were extracted from the actual HPC readback report, not rehashed locally.
The new startup XUP and full MPI continuation remain HPC gates. No performance
or scientific acceptance claim beyond U10R is made. A full physical trajectory
and independent BF field validation must precede P3–P24 generalization.
