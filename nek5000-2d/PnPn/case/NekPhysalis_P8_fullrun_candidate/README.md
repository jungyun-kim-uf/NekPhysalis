# NekPhysalis P8/P6 fixed-dt full continuation candidate

This is an actual standalone solver source recovered from the uploaded backend
(`Stage15ST`, Stage15U path), with a modified output/continuation driver.
It is **not** native Nek5000 PNPN, not a full 12-order sweep, not the quiescent
physical ramp case, and not a newly validated MPI/CFD run.

## Run on existing HPC
Unzip beside Stage15ST and Stage14Q_MPI_trajectory_gate.
`bash submit_p8.sh` uses successful Job 54382981's expected Step 122–124
checkpoint directory and continues 125–40000. Override the location by
passing the actual checkpoint directory as the first argument and the accepted
restart step as the second, e.g. `bash submit_p8.sh /path/to/results 1000`.
NEK_ROOT, CASE_ROOT, ST, GATE_DIR, GS_LIB and SLURM_ACCOUNT can be overridden.
No job is submitted if required inputs, existing SHA256 manifests or checkpoint
layout/finite/replication checks fail. Original files remain untouched.
The original solver checks BDF2 checkpoint replay and linear/physical gates.
Do not bypass checks or create missing binary fixtures from other orders.
32 MPI ranks, four-day walltime; actual completion within walltime is unknown.
The archived sources were compiled with serial communication stubs only; the
actual GSLIB/MPI build and full-domain calculation must be verified on HPC.
No automatic resubmission; remove/move submitted_job.txt only after reviewing
the previous job and deliberately selecting a verified restart.

## Outputs
Exact original wall monitor every step. Surface distribution at 1024 original
Gauss-Legendre points every 100 steps; pressure and traction follow the
existing surface-mean gauge and monitor's stored normalization, not guaranteed
raw dimensional pressure. `ut_m_s` is oriented from upstream to downstream
in increasing theta. The original 20,001-angle maxima are retained.
At each 1000-step milestone retain three consecutive rank states for BDF2
restart, including final 39998–40000. A completed-write marker does not
replace checkpoint verification. A job killed before a milestone may require
recomputing from the last complete triple.
The exterior nodal CFL is a conservative estimate using min GLL/GLJ spacing
and max component sum for the exterior only; not an exact Nek5000 CFL or
composite-patch CFL, not an adaptive timestep controller. No dt change is made
to the frozen operator. Values >0.2 are logged for review, not treated as
a mathematical stability failure.
The 12-order CFL plan assumes |uz|+|ur| <= 1.5 m/s for screening, a uniform
5 mm element and GLJ alpha=0,beta=1. These are planning assumptions.
The dt cap of 1e-4 s is a provisional temporal-accuracy safeguard for the
0.002 s physical ramp of future native cases, not part of the P8 continuation.
`cfl_plan.csv` lists estimated per-P fixed steps to reach 0.8 s; it is not a
set of validated solver settings. P8 continuation stays at dt=2e-5.
A–Z raw composite probes, full near-field profiles, BF L2 errors and the other
11 polynomial orders are not implemented in this driver. Do not interpret
surface monitor output as the full requested P test. The native 9M/9P sources
recovered in the archive are earlier implementations and not a validated
replacement for Stage15U.

## Postprocess and archive
After execution (or for a failed job with completed steps):
`python3 postprocess.py results_p8_JOBID`
`bash collect_p8.sh JOBID`
Use `bash collect_p8.sh JOBID --full` to include milestone checkpoint archives.
The postprocessor excludes monitor-only records that did not reach the
post-advance CFL log. It cannot establish matched BF accuracy.

## Verification
`bash build_serial_test.sh` compiles against the recovered serial stubs. It
does not perform CFD. `serial_build.log` is the actual build log.
`tests.log` records shell syntax checks and synthetic postprocessing/collection.
The unmodified source archive SHA256 was
7a80307a563c65359ee9b2e0fc7655d9507be5667ca26cacf3124fe57cca00b1.
No runtime input binary or original input manifests were included in that
source-only upload. They must still exist at the original HPC paths.
