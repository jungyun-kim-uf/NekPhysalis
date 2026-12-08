# NekPhysalis_Stage_001_U20_representation_gate

**Status:** local representation tests executed; actual CFD candidate not approved. HPC read-only audit required on existing checkpoints. No modification of U20, no compilation, no time advance, no new CFD case. Source main commit `238b947e15d144fbf0eae413d97a657f36bcdbcc` (GitHub refreshed). Inputs: U20 P08 `set.usr` (`s35ad_y0`, `s35ad_axisym8_vel`, `s35ad_axisym8_press`), final `stage35AD_signature.dat`, `set.par`; previous `BASELINE_FINAL` and `NekPhysalis_baseline_verification.py`. Historical A03/9F and rejected extensions consulted in 2026-12-01 and 2026-12-02 handovers. Nek5000 Reference Library, Kovasznay Solution section, documents exponential convergence on smooth analytic solution for PN/PN-2 and splitting, not a guarantee for an immersed particle cut element.

## Research decisions
- Baseline is APS/U20, not U11. Only two development goals: raw SEM wall no-slip/no-penetration and velocity + pressure p-convergence. See `VALIDATION_CHECKLIST.md`.
- Cut-element geometric model: z/a in [-1,0] or [0,1], r/a in [0,1], native GLL axial/GLJ radial nodes. P8 final frozen coefficients held fixed across P, to isolate approximation space. Exterior analytic Lamb is a mathematical target, not independent BF and not asserted valid as physical flow beyond q/a=1.14. Two elements independently fitted, all exterior DOFs optimistically free (no cage constraint, no shared interface continuity, no PDE constraint). Least-squares rank cutoff 1e-12. No surface values fitted and no CFD modifications. Wall maxima are sampled, not guaranteed suprema. `rigid_nodal` is analytic node interpolation (zero inside), not actual U20 solution. `rigid_exterior_L2` minimizes exterior error on the whole cut-element exterior, not the near shell alone. Its near-shell metric uses filtered quadrature, so `near_shell_gate.py` separately integrates the shell with exact angular splitting. No rigorous lower bound is asserted due to finite quadrature/rank truncation. Near-shell-only fit has extreme ill-conditioning and nonphysical outer values. Regularized free fit variants penalize interior norm; they are diagnostics, not admissible flow fields. Pressure diagnostic fits native polynomial degree P-2 without cage constraints, not the U20 pressure solve. Interior pressure penalty is mathematical and not gauge-invariant as an optimization; comparison errors are gauge-free.
- `local_results/representation.csv`, `near_shell_rigid_best.csv`, `pressure_representation.csv` contain all 12 polynomial degrees. Exact frozen analytic wall max = 2.01e-15. Rigid-nodal P24 tangential RMS 2.43e-2. Whole-cut rigid L2 P24 exterior relative error 8.30e-3; near-shell-only rigid fit P24 near-shell relative 1.17e-2, nodal speed 3.34e8, condition 3.99e14. Free P8 fit gives small exterior error but interior RMS 1.94e3. Free P24 fit reaches 6.39e-13 exterior relative error in this relaxed test, but no PDE/continuity/conservation validation. Bounded 1e-6 regularization at P24 still misses normal/tangential wall gates and sampled maxima. Pressure degree P-2 can approximate frozen exterior pressure to small error when unrestricted; no evidence native PNPN-2 alone is the cause. Do not choose a new solver or wall constraint based on this result.
- New HPC CFD is premature. Required next input is matched-time physical-domain comparison from existing U20 P3–P12 and BF P24, not another full run. Existing repo summaries compare U20 t=.8 with BF t=.4. The saved fields are not present in the local container or repo tree. Audit reads t=.4 U20 and BF, verifies times from field headers, compares common physical points, and outputs quadrature-refined diagnostics. BF reference uncertainty remains; this is a baseline audit not a final validation. Raw saved output pressure interpolant (not native pressure DOFs). BF surface traction uses nominal sphere area with BF radial offset documented; independent surface gauge and whole-volume gauge comparisons both reported. Exact cut interface/pole one-sided maxima not certified. Conservation and Lamb/CV force closure not yet completed. Wake box is a proposed diagnostic: 1<=z/a<=20, r/a<=4.

## Local reproducibility
Python 3 + numpy + scipy. Executed here:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python local_gate.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python pressure_gate.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python near_shell_gate.py
OPENBLAS_NUM_THREADS=1 python test_postprocess.py
```
Manufactured tests: uniform interpolation + derivatives max 3.975e-13, BF-like affine quadrature interpolation + derivatives max 1.648e-13, volume error 1.483e-21. Python syntax and bash syntax checked. Actual pymech field reads, BF curved geometry, Slurm submission and MPI compilation were NOT run locally; pymech and actual checkpoint files unavailable. Audit fails closed on missing files, time/degree mismatch, unexpected uniform geometry, BF domain mismatch, negative Jacobian, uncovered shell points. The reference module is taken read-only from pinned Git commit in existing checkout; not included as an invented replacement. Its real BF point-location routine may be costly and must be tested on HPC.

## HPC execution (existing checkpoints only; no solver build)
Extract into a new directory, not in original U20 case. Activate Python environment with numpy scipy pandas pymech (reference baseline used pymech 2.0.1). Use real paths if these historical paths differ. Existing git checkout must contain pinned commit. No GitHub modifications.
```
sha256sum -c NekPhysalis_Stage_001_U20_representation_gate.tar.gz.sha256
tar -xzf NekPhysalis_Stage_001_U20_representation_gate.tar.gz
cd NekPhysalis_Stage_001_U20_representation_gate
sha256sum -c SHA256SUMS.txt
# use your existing postprocessing Python environment, e.g. conda activate plot
export REPO=/home/jungyun.kim/NekPhysalis_GitHub
export U20_ROOT=/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED
export BF_ROOT=/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24
bash submit.sh
```
Six independent postprocessing jobs, max 5 simultaneous; each 1 CPU, 12G memory requested, 4h limit. **Not CFD**: no reason for 32 MPI ranks. No partition/account/QoS explicitly set. Actual CFD defaults remain 32 ranks per case, max five parallel. Do not submit again into existing results directory. If checkpoint names differ, inspect field headers and use `postprocess.py --field ... --bf-field ...`; do not override time check. `submit.sh` checks Python deps, extracts pinned verification module, submits array. Read `logs/` if blocked. No new simulation needed if original checkpoints exist. If missing, report which before regenerating.

## Postprocessing & packing
After jobs finish:
```
bash collect.sh
```
Upload generated `NekPhysalis_Stage_001_U20_representation_gate_results_*.tar.gz` and `.sha256` together, including failed logs and missing-order status. Do not upload all large raw fields unless requested. `results/volume_summary.csv` includes global/near/exterior/wake velocity and pressure L2, strong divergence and quadrature refinement; `results/surface_summary.csv` includes exact sphere slip/penetration RMS and sampled maxima, flux, BF pressure/shear/traction and signed surface force decomposition. Individual surface CSVs preserve angular distributions. No automatic PASS of research gates; reference uncertainty and quadrature need review. If failure occurs before submission, capture stdout/stderr and report it; rerun only in a fresh audit directory.
