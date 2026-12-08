# Stage005 v2 — compile-only correction (2026-12-08)

All five Stage005 jobs 54645708–54645712 failed at `set.o` compilation, with zero actual timesteps. Result archive SHA256 verified. `np005_wall_phase` declared local `pi`, conflicting with `real pi` in actual Nek `TSTEP` (`common /tstep3/ pi`; GitHub main commit 8b2d7cb799963e797a65d351f97dc548878e4302, TSTEP blob 2757e882c1e8463542fe4799321952e85fbcf596). Rename the three local occurrences to `np005_pi`; no physics, parameters, mesh, ranks, timestep, acceptance criteria, or sampling/phase algorithms changed. Compared all five regenerated `set.usr` against returned actual failed sources; exactly this local rename, no other source differences. `probe.slurm` now records build_exit_code.txt even on build failure and `collect.py` exposes it. Use a fresh v2 directory; do not overwrite v1 or its probes.

Regression: original source reproduced the same compiler error using a TSTEP-like `pi` common declaration; corrected kernel compiled for all 12 P, all 1728 sampler points max error 1.110e-14; actual pre/post wall routine tested on 13824 points, max 6.217e-15, shared `pi` unchanged. `test_native_v2.log` and `test_analysis_v2.log` are new executed tests. This is still serial stub verification, not full Nek build or MPI execution. All five original case settings remain unchanged, 32 ranks for P<=10 and 64 for P>10. Original Stage005 diagnostics and limitations below remain applicable.

---

# NekPhysalis_Stage_stage005 — native extraction / projection gate

## Scientific question and decisions (2026-12-08)
Track C, APS/U20 native PN/PN-2. Goal 1 = actual raw SEM wall normal/tangential error; Goal 2 = actual velocity and pressure convergence. Keep the existing VALIDATION_CHECKLIST.md thresholds. Do NOT introduce numerical wall constraints, IBM direct forcing, enrichment, a post-solve overwrite, or a separate wall fitting objective. Keep uniform carrier mesh and single-pass Physalis (n_phys_inner=0). No production claim.

Read-only GitHub main head 8b2d7cb799963e797a65d351f97dc548878e4302, updated Dec 8: cases_noslip Stage001/002/003/004 README files; native core navier1.f (39a273b7fbdb05aaa2b6f109a60bc6767170c8ee), induct.f (f4cf056d771c2cc97be690b87e0d74292335bc2d), navier5.f (2c5fa5ced85d089ed90394d9d485701a6036fbdc), genxyz.f, coef.f, drive2.f, TOTAL and constituent headers inspected. PARALLEL not available in GitHub; full original private core verified on HPC before patch. No Git writes. Actual Stage004 archive SHA256 0c86eee49eb92ea8c437a47c4b485d3ca1951c0cf6dad52e5cc7ea6e9470eec5; result archive SHA256 519db730c77625f12b8b176e463956f0cdb23fa60c24ef92692d687a36dc8137 (matches supplied checksum). Original package input manifest verified.

### Findings
1. Raw velocity trace is the sum of analytic interpolant error and actual-minus-interpolant discrepancy. The latter is not uniquely attributable to projection. Stage003/004 actual P6/P8 discrepancies and dt sensitivity justify testing other paths. The existing `cdabdtp` and `incomprn` already use a common free-velocity mask; do not repeat that historical fix or remove cage masks.
2. `s35ad_axisym8_update` feeds native axis GLJ coordinates/velocity to `fgslib_findpts` (GLL parametric basis) and `mappr` maps M2 to M1 and averages elemental boundaries. `coef.f` declares axis GLJ M1 and GJ M2; `genxyz.f` selects native axis abscissae. The GLL-parametrized geometry may locate physical coordinates while interpolating the velocity incorrectly. The native discontinuous M2 pressure should be sampled in its own basis, not the continuous averaged M1 surrogate. These are mathematically different operators. Verify actual same-state mismatch, not just infer it from source. Output M1 pressure is not native pressure.
3. `replay004.py`: actual stored q/a=1.14 GL768 output ring, cell-aware local theta interpolation at GL48, orders 10 and 14 agree to ~1e-14 in velocity. 24 mode comparisons, 8 actual snapshots. Max absolute velocity scalar-product difference vs actual live logged product P5 .003377, P8 .000795. Saved-output pressure product difference P5 .008814, P8 .001285; cannot infer native pressure error from output pressure. Same physical step, not proven identical internal solver phase. Actual solver extraction mismatch is supported, but the relative contribution of GLJ, mapped pressure and phase must be directly measured. No claim that this alone explains all wall error.
4. `local_study.py`: fixed Stage002 map vs rigid interpolation across ALL P=3,5,6,8,10,12,14,16,18,20,22,24, h/a=1,.5,.25, two coefficient vectors from archived U20/Stage003 (144 evaluations). All use identical native GLL/GLJ tensor nodes. Frozen U20 P8 mature coefficient vector with same continuation: h/a=1, P8 Un/Ut=.00243567/.00869897; P12=.00012137/.00055458; P16=.00001053/.00005617; P24=.000000513/.000003242. At h/a=.5 P12=.000001232/.000014814; at h/a=.25 P8=.000000320/.000005422. Rigid P24 h/a=1 Ut=.024298. These are interpolation results only, not lower bounds or CFD convergence. For a manufactured radial quadratic, GLL-parametrized GLJ warp surrogate error P3 .013089, P8 .000591, P12 .000152, P24 .000014; native evaluation ~roundoff. Legacy surrogate is not a local GSLIB run; actual same-state log will verify. No new continuation fitted to wall or tuned for a particular P.

## Code changes
- `np005_native.f`: cached tensor barycentric sampling at the actual physical M1 velocity nodes and M2 pressure nodes, direct native `vx,vy,pr`. Axis GLJ/GJ and non-axis GLL/GL accepted. Validate affine separable geometry and actual abscissae against Nek WZ arrays, deterministic owner = minimum global element ID, unique owner verified using a collective reduction. Fixed static sphere and uniform rectangular mesh only; no moving or curved mesh support. Geometry and coordinate integrity checks are not physical convergence tolerance changes. Coordinates are cached and must stay fixed. Same P-2 pressure space, no averaging/projection of native pressure for extraction; off-grid interface tie owner is deterministic, not an arbitrary blend. GL48 sampling radius, harmonic basis, relaxation and Lamb reconstruction unchanged.
- `generate.py`: use exact existing Stage004/003/002/U20 base sources; patch just before scalar products. In native variant replace the three legacy sampled arrays with direct native samples. In legacy control leave them unchanged. Both log legacy and native values on same numerical state (step0-10, every25, final). Legacy sampling is still evaluated for diagnostic comparison every step, so do not use this version to assert production speed gains. The existing Stage004 active-beta guard and before/raw/after logs remain.
- `prepare.py`: verify original 151-file full private core, copy it to new probes only, instrument `induct.f` immediately before/after `opadd2cm` in INCOMPRN. The same free mask, pressure solve, history, velocity update, tolerance and all equations are unchanged. The added calls sample 192 midpoint angles at true wall and log signed numerical velocities; no writes to live fields. `core_patch.diff` and executed checksums retained. Analyzer separates pressure correction delta and its cross term from pre-existing wall error; do not treat RMS differences as additive.
- `analyze005.py` independently computes both legacy and native GL48 projections, raw Lamb coefficients, separate pressure/velocity contribution, comparison with active phase logs and wall correction contribution. `compare005.py` matches physical times; never interprets these comparisons as BF accuracy. Existing raw output-field diagnostics retained. `physical_acceptance` deliberately remains false; actual BF comparison still needed.

## Five independent cases (new rank policy)
All Re100, U6400, h/a=1, S1/S1, q/a=1.14, HN3, GL48, BDF2, same native tolerances and initial conditions as their respective controls, one-pass. P<=10: 32 MPI; P>10: 64 MPI. Up to 5 independent jobs. No account/QoS/partition.

| Case | dt | Steps | Time | Ranks | Comparison |
|---|---:|---:|---:|---:|---|
| P05_rigid_native | 2e-5 | 1000 | .02 | 32 | Stage003 P5 rigid (avoid rejected Stage004 P5 map) |
| P06_new_native | 2e-5 | 1000 | .02 | 32 | Stage003 P6 selected map (same map); old RMS in previous_evidence |
| P08_new_native | 1e-5 | 2000 | .02 | 32 | Stage004 P8 same map and dt |
| P12_extension_legacy | 1e-5 | 500 | .005 | 64 | matched-rank, matched-time control |
| P12_extension_native | 1e-5 | 500 | .005 | 64 | new extraction only |

P12 pair is intentionally a shorter startup gate because Stage004 higher P pressure iterations/CFL were very high; not a comparable-time p-convergence study with P5/6/8. No P16 rerun until high-order startup pathway diagnosed. All requested degrees are supported by generator and local sampling test; default 5 cases isolate causal changes, not a claim of validated P3-P24 CFD. Baseline interior choices differ across P, hence compare within P only. Do not use final short-run drag against steady BF. If a case is still running, collect can capture incomplete diagnostics but cannot accept it.

## HPC procedure
The same working prerequisites as Stage004: full original U20 private core, pinned Git commit 238b947e15d144fbf0eae413d97a657f36bcdbcc, original mesh/map and build toolchain, existing Python environment numpy scipy pandas pymech. The package includes source, generator, SIZE template, set.par and STAGE12, diagnostics and scripts. Native mesh/map and complete original private core are intentionally loaded from the user's existing verified files, not bundled or replaced with upstream Nek. Preparation verifies hash of source, mesh, map and all original core files. Source and prior runs are read-only. Stop on a hash mismatch.

```
sha256sum -c NekPhysalis_Stage_stage005_v2.tar.gz.sha256
tar -xzf NekPhysalis_Stage_stage005_v2.tar.gz
cd NekPhysalis_Stage_stage005_v2
sha256sum -c SHA256SUMS.txt
python -c 'import numpy,scipy,pandas,pymech; print("Python environment OK")'
bash submit.sh
squeue -u "$USER"
```

Default paths inherited from actual Stage004. Override REPO, NEK_BASE, U20_ROOT, CORE only if changed. Do not run submit again over existing probes; jobs.txt tracks submissions. One node and 32/64 tasks per node as requested; remove SBATCH_ACCOUNT/QOS/PARTITION overrides. Existing plot environment is sufficient. A walltime limit is not a runtime forecast. Build failure/abort logs must be returned. The full core was not present locally; actual integration compile/link and MPI execution require HPC. `NP005 uncovered point` or a geometry/owner check failure means stop and return logs; don't bypass verification.

After all jobs finish, including failures:
```
bash collect.sh
```
Upload `NekPhysalis_Stage_stage005_v2_results_*.tar.gz` and its `.sha256`. Raw field files remain on HPC; logs, samples, metrics, input/execute manifests, core patch diff, active and alternate sample/coeff histories, projection phase metrics and same-P comparisons included. `stage005_sampling.dat` rows: step,index,active,time,z,r,oldUz,oldUr,oldP,nativeUz,nativeUr,nativeP. `stage005_wall_phase.dat`: step,phase,index,time,z,r,Uz,Ur (phase 0 immediately before velocity correction; 1 after). `stage004_coeff_phase.dat` retains actual before/raw/after record name. Need ensure physical wall error gates, pressure/divergence/force and CFL preserved even if sampling integrity passes. No relaxed final thresholds.

## Local verification (actually executed)
- `local_study.py`: 144 h/P/coefficient/representation evaluations, 12 manufactured warp tests. `local_hp.csv`, `local_warp.csv`, `local_study.log`.
- `replay004.py`: 24 rows actual archived ring replay, `replay004.csv`.
- `test_native.py`: compiled actual Fortran sampler with serial mock Nek includes / collective stubs, 1728 manufactured points (all 12 orders x 3 mesh scales x 48 points), max abs 1.110e-14. Tested exact degree-2 velocity and degree-1 native discontinuous pressure, shared face owner choice; not a complete native MPI or full-degree manufactured test. All 12 P source/SIZE/Slurm generation fixtures and 5 default case fixtures passed. Core patch anchor fixture passed. Actual core headers inspected and wx/wy name collision removed. `test_native.log`.
- Actual 004 recorded scalar product -> raw coefficients formula replay: 295 step groups, max relative 1.409e-13, including partial failed cases (algebra check only). `test_analysis.py`: manufactured active sample/phase replay and coordinate fault rejection. `test_analysis.log`. Python compilation and Bash syntax. No local full Nek build/link, MPI runtime, BF reference or new nonlinear physical CFD result. Do not claim Goal1 solved from local tests.

## Sources
- https://github.com/jungyun-kim-uf/NekPhysalis/tree/8b2d7cb799963e797a65d351f97dc548878e4302/nek5000-2d/PnPn-2/cases_noslip (Stage001-004 research history).
- https://github.com/jungyun-kim-uf/NekPhysalis/tree/8b2d7cb799963e797a65d351f97dc548878e4302/nek5000-2d/PnPn-2/core (native source inspected, no writes).
- https://nek5000.github.io/NekDoc/ and supplied Nek5000 Reference Library (SEM, native discretization).
- Zhang & Prosperetti (2005), https://doi.org/10.1016/j.jcp.2005.04.009 (analytical cage matching); Gudmundsson & Prosperetti (2013), https://doi.org/10.1016/j.jcp.2012.08.049 (scalar products); Sierakowski & Prosperetti (2016), https://doi.org/10.1016/j.jcp.2015.12.057 (analytical wall condition and cage/pressure treatment). These articles do not prescribe a raw finite-order SEM trace exactly zero.
