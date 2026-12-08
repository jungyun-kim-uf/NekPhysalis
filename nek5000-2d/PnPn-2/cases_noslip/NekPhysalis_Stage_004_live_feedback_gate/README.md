# NekPhysalis Stage 004 — live-feedback gate

## Purpose and scope
This is a follow-up to the uploaded Stage003 bounded-transfer results, not a production NekPhysalis release. Original U20 PN/PN−2 solver, native mesh, cage rule, Lamb velocity/pressure reconstruction and scalar-product extraction retained. No additional wall constraint, direct forcing, post-solve overwrite, enriched patch, or particle-local refinement. Neither Goal 1 (actual raw SEM wall velocity) nor Goal 2 (actual velocity and pressure spectral convergence) is achieved yet. All final validation criteria in VALIDATION_CHECKLIST.md are unchanged.

Stage003 P6/P8 actual short trajectories improved surface velocity, divergence, and leakage. P5 rigid completed. Stage003 P16 rigid and extension are invalid as live Physalis trajectories: the generator replaced `e` with `d` in the entire assignment, turning `beta_coeff` into `bdta_codff`. Both executed sources and phase logs show active beta=0; Lamb Cd=0, fourth field SHA256 identical. Normal exit does not imply scientific success. The error is corrected here. Stage004 separately audits actual before/raw/after coefficient values and refuses a wrong beta at runtime.

## Research decisions
- P5: regularized continuation `j2k4_P5_L0.0001`; same linear Lamb-dependent radial construction, no wall target. For identical final P5 rigid coefficients, local shell relative error 23.35% (Stage002) -> 2.82%; sampled interior max 2.701 -> 1.384. Frozen representation only. Penetration/slip still far above final gates. Fit uses analytic unit modes, not actual trajectory targets. Actual coefficients used in screening, not independent validation. Energy regularization does not impose a hard pointwise speed bound.
- P8: exact Stage003 selected kernel retained (text equivalence checked against executed source). P12: exact Stage002 continuation retained. Test a factor-two smaller dt while preserving nominal coefficient-relaxation time scale: beta(dt)=1-(1-0.01)^(dt/2e-5). Match final physical time 0.02. This is a joint temporal sensitivity test, not an isolated beta study or a guarantee of lower errors. P8 and P12 have same-map references. Actual-minus-representation discrepancy suggests coupling matters; it does not alone prove temporal error.
- P16: repeat Stage003 intended live rigid/extension pair with corrected beta, dt=5e-6, 1000 steps, t=.005. Same map for extension as Stage002; this tests startup feasibility, not convergence. Both dt and per-step beta differ from Stage002. No reference to t=.02 cases as a matched physical time.
- Local screening `screen004.py`: 30 maps, 897 evaluations; `actual_vs_representation.csv`: P6/P8 actual surface minus analytic-interpolant decomposition. Multi-P maps screened but no compelling common map preserving existing P6/P8 accuracy was found; do not infer fixed-formulation spectral convergence from P-specific maps.

## Cases
All 32 MPI ranks, same U6400, h/a=1, Uout-S1/Pin-S1, q/a=1.14, HN3, GL48, Re100, native BDF2, same initial conditions and tolerances. Five independent jobs. No explicit account/QoS/partition.

| case | dt | steps | final time | beta | target |
|---|---:|---:|---:|---:|---|
| P05_new | 2e-5 | 1000 | .02 | .01 | regularized continuation stability |
| P08_new | 1e-5 | 2000 | .02 | .00501256289338 | same Stage003 map, temporal sensitivity |
| P12_extension | 1e-5 | 2000 | .02 | .00501256289338 | same Stage002 map, temporal sensitivity |
| P16_rigid | 5e-6 | 1000 | .005 | .00250943006632 | corrected live rigid startup |
| P16_extension | 5e-6 | 1000 | .005 | .00250943006632 | corrected live continuation startup |

Write interval is steps/4; the final time is matched to prior P5/P8/P12 comparisons. P16 has a shorter physical horizon. 8h SLURM limit is not a predicted runtime. P16 may remain expensive or fail. Do not promote failed snapshots.

## Run on HiPerGator
Copy both archive and checksum into a new directory. Run:

```bash
sha256sum -c NekPhysalis_Stage_004_live_feedback_gate.tar.gz.sha256
tar -xzf NekPhysalis_Stage_004_live_feedback_gate.tar.gz
cd NekPhysalis_Stage_004_live_feedback_gate
sha256sum -c SHA256SUMS.txt
python -c 'import numpy, scipy, pandas, pymech; print("Python environment OK")'
bash submit.sh
squeue -u "$USER"
```

The existing Python environment with pymech is needed. `submit.sh` defaults to previously supplied REPO, NEK_BASE, U20_ROOT and CORE paths. Override via environment only if actual paths changed. Pinned Git main 238b947e15d144fbf0eae413d97a657f36bcdbcc (read-only); source/mesh and 151 full-core files checked against archived executed Stage002 hashes. The archive does not bundle a full Nek5000 core or native mesh files: preparation obtains exact verified inputs from the user's existing HPC checkout/core. No fallback to an arbitrary version. New independent probes directory created; refuses overwrite. Do not blindly resubmit if partial sbatch failure: check jobs.txt.

When all jobs are terminal:

```bash
bash collect.sh
```

Upload both `NekPhysalis_Stage_004_live_feedback_gate_results_*.tar.gz` and corresponding `.sha256`. Archive contains actual raw sampled surface/rings/shell/exterior, force diagnostics, phase logs, compile/solver errors, matched-time comparisons, source manifests and audit flags. Native full fields remain on HPC. Missing/invalid runs are skipped by comparisons but retained as diagnostics. `stage004_coeff_phase.dat`: first 30 steps, every 25 thereafter and final; positive harmonic n record has time, dt, before/raw, pressure and velocity scalar products, beta; next record with negative n records actual committed P/Phi. `feedback_audit.py` independently checks pair identity, update arithmetic, expected beta/dt/time, log coverage, nonzero live update and final coefficients, and solver status. This is a live-feedback integrity gate only, not physical validation. No numerical acceptance threshold relaxed.

## Local tests and limitations
`test_local.py`: 26,156 standalone compiled kernel evaluations against Python, max abs 5.95e-13; five mock case-generation fixtures. `test_feedback.py`: manufactured valid/zero/missing/wrong-update log fixtures, actual generated assignment + runtime guard compiled in isolation, zero-beta rejected in each case. Python compile, Bash syntax, SHA256. Full Nek build/link, MPI execution, actual new physical trajectories and BF accuracy not tested locally. P16 prior 1000-step output is INVALID; do not treat any reported P16 surface metrics as valid. P6/P8 observed improvements are not independent BF validation. No production claim. The full field errors and systematic spectral convergence remain unresolved.

## Sources
- Original U20 source: https://github.com/jungyun-kim-uf/NekPhysalis/tree/238b947e15d144fbf0eae413d97a657f36bcdbcc/nek5000-2d/PnPn-2/verification/U20_spectral_convergence (pinned native PN/PN−2 implementation, mesh, cage coupling and sampling).
- Stage002 all-P archive and Stage003 bounded-transfer archive (executed input files, actual diagnostics); hashes checked. Stage003 result comparison is not BF error.
- Nek5000 Reference Library, supplied project PDFs; https://nek5000.github.io/NekDoc/ (native SEM framework).
- Zhang & Prosperetti (2005), https://doi.org/10.1016/j.jcp.2005.04.009; Gudmundsson & Prosperetti (2013), https://doi.org/10.1016/j.jcp.2012.08.049; Sierakowski & Prosperetti (2016), https://doi.org/10.1016/j.jcp.2015.12.057 (Original Physalis and coefficient extraction). The continuation regularization and diagnostic choices are new research candidates, not claims that the articles prescribe them.
