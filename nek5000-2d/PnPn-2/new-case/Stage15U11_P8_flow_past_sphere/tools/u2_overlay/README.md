# Stage15U2 P8 solver reduction — Track B

Status: research benchmark overlay, not native PNPN, not production, no new HPC results yet.
Base: `jungyun-kim-uf/NekPhysalis` main commit `8b3895e6d4c23b734cf85f8b0e770e705a76ad5c`, `nek5000-2d/PnPn/case/NekPhysalis_Stage15U_P8_fast`. Original physical and numerical settings retained: frozen P8/P6 continuous mixed, HN8, 6400 elements, BDF2/EXT2, dt=2e-5, 32 MPI, graddiv eta=4, original monitor/history/extraction, original outer FGMRES tolerance and residual checks, original checkpoint format. Native PNPN and P3–P24 are not implemented by this overlay.

## Reason for this experiment
Job 54460945 triangular tail (129–136): 4.120933 s/step mean; 19.5 FGMRES iterations, 78 inner inverse calls, 285 coarse/Schwarz applications per step. Coarse LU 1.933510 s, coarse reduction 0.101467 s, Schwarz GS 0.446488 s, local Schwarz 0.251856 s, weighted inner 0.136492 s. Timers are separate rank maxima; do not add inclusive timers. U20 input settings match P8, dt, 40000 steps, 6400 elements and 32 ranks, but HN, pressure continuity, coupling and tolerances differ; its reported 2 h (0.18 s/step) has not been independently timed on the same hardware. Even deleting coarse LU alone does not achieve the target.

## Five modes, same allocation, same restart
- reference: FAST triangular, four original PCG solves per outer iteration; extra counters only.
- kernels: same four PCG solves, exact cross-block kernels and sparse patch reaction (if label audit permits).
- cycle: kernels + pressure mass assembled diagonal inverse, pressure stiffness one existing Schwarz/coarse cycle, first velocity H one existing Schwarz/coarse cycle, second velocity H local Schwarz only. Two coarse applications per outer iteration; no inner PCG.
- local: kernels + mass diagonal, pressure stiffness one cycle, both H local Schwarz only. One coarse application per outer iteration; no inner PCG.
- local_predict: local + a residual-minimizing warm/recycle combined initial guess, accepted only if recomputed true initial residual is lower.

All alternative inverses change ONLY the FGMRES preconditioner. Full target action, true residual verification, original patch LU/refinement, BDF history, coefficient closure and physical gates remain unchanged. No new wall forcing, numerical wall trace or output overwrite. Failure to converge within the existing 160-iteration cap is a failed candidate, not permission to change the tolerance. No speedup claimed before actual MPI timing.

Exact cross actions: original `outer_pre` computes full tensor action twice although only the pressure block of A(u,0) and velocity block of A(0,p) are needed. The specialized actions retain the same quadrature, radial metric and axis regularity, mask, sign, and relevant GS, eliminating the unused block and one GS each. `exterior_to_patch` computes local raw residual contributions only on elements carrying a port. The original port reaction is sum over assembled rows weighted by inverse multiplicity; direct local summation is equivalent when every shared label has one consistent port ID (including zero). That contract is audited across ranks; if false, original full reaction path remains active. Two actual fixture-vector audits compare divergence, gradient and reaction with original actions, with scaled max defect <=5e-12; `U2_PORT_DIRECT F` means sparse reaction disabled, not proven. The tolerance is a NEW kernel-equivalence check, not a relaxed physical or solver gate. Target matrix and history files remain read-only.

## Run on HiPerGator
From the parent Stage15 research directory:
```
unzip -n Stage15U2_P8_solver_reduction.zip
cd Stage15U2_P8_solver_reduction
sha256sum -c SHA256SUMS.txt
cd ..
python3 Stage15U2_P8_solver_reduction/prepare.py NekPhysalis_Stage15U_P8_fast Stage15U2_P8_BENCH
cd Stage15U2_P8_BENCH
sha256sum -c SHA256SUMS.txt
python3 audit_mpi_gate.py ../NekPhysalis_P8_fullrun_candidate/results_p8_54440861 998 999 1000
unset SLURM_ACCOUNT SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION
BENCH_STEPS=32 bash submit_p8.sh ../NekPhysalis_P8_fullrun_candidate/results_p8_54440861 1000
```
If the checkpoint audit fails, do not use that triple. A known earlier reference is default `bash submit_p8.sh` (Stage15ST Step124). No active job is stopped or modified by these commands. Use a new output directory for any repeat. Exact FAST SHA manifest is verified, except historical tests.log may be absent in GitHub checkout. The original frozen Stage15ST/Stage14Q fixtures and GSLIB must already exist on HPC; the inherited submit script checks them, their hashes, ABI and restart payload. No binaries included. The script submits one 32-rank job, five modes sequentially on one node for fair timing. Default 32 steps (24–100 allowed), 12 h walltime. No forced account/QoS/partition. Does not automatically launch a full run. A single allocation avoids hardware differences, not necessarily all temporal load variability.

```
JOB_ID=$(cut -d';' -f1 submitted_job.txt)
squeue -j "$JOB_ID"
tail -f "u2_${JOB_ID}.out"
# after completion (also collect rejected runs)
bash collect_u2.sh "$JOB_ID"
```
Return `U2_BENCH_*.tar.gz` and `.sha256`. The large checkpoint binaries remain on HPC; the report is generated using them before packaging. If reference fails, the script aborts; partial logs preserved. If no candidate passes regression, report does not select one. `near_U20_target_0p36` is a proposed screening flag (<=4 h per 40000 steps), not final acceptance or an altered accuracy gate. A best candidate only signifies regression and >=1.10 speedup relative to matched reference, not U20-level performance. If benchmark succeeds, next require longer matched trajectory, independent BF field comparison, full physical acceptance, and native PNPN bridge.

## Local verification
`python3 tests/test_kernels.py` and `python3 tests/test_block.py` compile hash-verified original tensor/outer/coupled/block/coarse sources with new kernels and a serial shared-node stub, GNU Fortran bounds/FPE checks. 30 synthetic P8/P6 tensor cases with axis and off-axis elements, shared labels and nontrivial T/S: max scaled differences zero in the recorded run. Inconsistent port ID test rejected. Local one-level Schwarz, mass diagonal, one-cycle and original PCG passed. These are synthetic input tests, not actual CFD or MPI. Original full solver_session text inspected via GitHub; unique patch anchors checked; source overlay is generated on HPC because complete source and frozen data are not locally mounted. Actual MPI build, rank behavior, timing and physical convergence remain untested. Review `tests/*.log`. No Github changes made.

References: https://github.com/jungyun-kim-uf/NekPhysalis/tree/main/nek5000-2d/PnPn/case/NekPhysalis_Stage15U_P8_fast ; https://github.com/jungyun-kim-uf/NekPhysalis/tree/2d-pnpn2-baseline/verification/U20_spectral_convergence/P08 ; https://nek5000.github.io/NekDoc/theory.html .
