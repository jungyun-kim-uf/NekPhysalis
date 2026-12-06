# NekPhysalis U20 — P6 cold-start 64-MPI diagnostic run

**Source:** User-uploaded archive `NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED.tar(1).gz`. This is a *separate* diagnostic copy, not a patch to an existing converged run.

## 1. Exact production parameters retained

| Parameter | Original P6 | Diagnostic P6 |
|---|---|---|
| Elements | 6400 | 6400 |
| Velocity GLL | lx1=7 (P6) | unchanged |
| Harmonic truncation | N=3, GL=48 | unchanged |
| Lamb extraction | q/a=1.14 | unchanged |
| Velocity/pressure cage | Uout-S1 / Pin-S1, mode=1008 | unchanged |
| Axisymmetric NS | yes, no swirl | unchanged |
| Fixed sphere, Re_D=100 | yes | unchanged |
| dt | 2.0e-5 | unchanged |
| Total steps | 40,000, t=0.8 | unchanged |
| Original MPI | 32 | **64** |
| SIZE lpmin | 32 | **64** |
| Initialization | cold start | **cold start (t=0)** |

`set.par` and `set.box` are byte-for-byte copies of the uploaded P6 case. No undocumented `.par`/`.rea` parameters have been added. `set.usr`, `core/induct.f`, `core/bdry.f` contain only the diagnostic calls below.

## 2. Install and execute on HiPerGator

Upload `NekPhysalis_P6_64MPI_diagnostic.tar.gz` into your U20 directory:

```bash
cd /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/00uniformmesh/NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED

tar -xzf NekPhysalis_P6_64MPI_diagnostic.tar.gz

cd NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_64MPI

python3 preflight_Q6_diag.py
python3 postprocess_Q6_diag.py --self-test
sbatch set.slurm
```

This runs 64 MPI tasks on one 64-core node. It creates a private `.nek_uniformmesh` source tree for compilation and never modifies sibling P3/P5/P6/... cases. The batch script refuses to overwrite existing field/diagnostic outputs: **for a rerun, create a fresh copy of this case rather than deleting/overwriting results**.

If the Python automatic postprocessing step fails or you wish to rerun only postprocessing:

```bash
python3 postprocess_Q6_diag.py --root . --out Q6_DIAGNOSTIC_ANALYSIS
```

Dependencies: `python3`, `numpy`, `pandas`, `matplotlib`. The Fortran simulation does not require Python until postprocessing.

## 3. Data recorded from the ACTUAL solver state

The **actual** `/physalis_masks_u/` and `/physalis_masks_p/` COMMON arrays and prescribed velocity/pressure values are written from their original in-memory data structures, not rebuilt using guessed geometry.

**Velocity records:** `Q6diag_vel_rank0000.csv` ... `Q6diag_vel_rank0063.csv`.

Columns:

```
phase,step,time,rank,local_element,global_element,i,j,k,
zone,inside_u,cage_u,z_a,R_a,s_a,
uz,ur,uw,uz_bc,ur_bc,uw_bc,dz,dr,dw,u_n,u_t
```

Zone 1 = actual inside-mask GLL node; 2 = actual velocity-cage GLL node; 3 = additional unconstrained neighboring GLL node with s/a<=1.5. All element-local copies are retained. Note: at free fluid nodes (`zone=3`), `uz_bc` and residual columns do NOT mean an imposed boundary condition; do NOT treat their difference from zero as a physical BC error.

**Pressure records:** `Q6diag_pressure_rank0000.csv` ... `rank0063.csv`, analogous zone codes for **PN-2 pressure** actual mask:

```
phase,step,time,rank,local_element,global_element,i,j,k,
zone,inside_p,cage_p,z_a,R_a,s_a,p,p_bc,p_diff
```

The stored `p_bc` is the prescribed pressure-gauge-dependent cage field at that stage. Postprocessing computes both raw and mean-shift-removed *gauge-free* cage mismatch. Pressure gauge is not a no-slip condition.

Captures at steps **1,2,3,10,100,1000,2000,...,40000**.

| Phase | Source location | Meaning |
|---|---|---|
| `PRE_PLAN3` | `set.usr/physalis_pre_plan3_hook` | Solver-side masks/BCs before numerical velocity/pressure solve |
| `BC_APPLIED` | `core/bdry.f / BCDIRVC` | Velocity immediately after applying the actual Dirichlet mask |
| `P_CAGE_BEFORE` | `core/induct.f / incomprn` | Pressure immediately before pressure-cage enforcement |
| `P_CAGE_AFTER` | `core/induct.f / incomprn` | Pressure after pressure-cage enforcement |
| `PCORR_BEFORE` | `core/induct.f / incomprn` | Velocity *immediately before* the pressure-gradient correction `opadd2cm` |
| `PCORR_AFTER` | `core/induct.f / incomprn` | Velocity *immediately after* the pressure-gradient correction |
| `POST_PLAN3` | `set.usr/physalis_post_plan3_hook` | Solution after `plan3` before updating/recomputing the Lamb coefficients |
| `POST_COEFF_UPDATE` | end of post-hook | Solution with potentially newly updated Lamb coefficient/BC arrays |

**Important timing:** the post-hook rebuilds masks and updates Lamb coefficients. `POST_COEFF_UPDATE` BCs are NOT necessarily the BCs prescribed in the prior `plan3`. Do not compare this post-update phase to pre-plan3 as if it were a single synchronous BC. The `PCORR_BEFORE`/`PCORR_AFTER` pair records the same timestep and the same original cage mask.

**Original U20 diagnostics are kept:** `stage37_convergence_history.dat` (logged cage residual/divergence), `stage27_postsolve_diag.dat` (raw and gauge-free pressure residual), `stage38_rings_*.dat` (SEM/Lamb on near-sphere rings), `stage35AD_signature.dat` (Lamb coefficients), field snapshots `set0.f0000*`. This is a full cold start and does not depend on a previous set0 field.

## 4. Main Python result outputs

```
Q6_DIAGNOSTIC_ANALYSIS/
  Q6diag_actual_velocity_GLL_map.csv
  Q6diag_actual_pressure_GLL_map.csv
  Q6diag_velocity_phase_metrics.csv
  Q6diag_pressure_phase_metrics.csv
  Q6diag_velocity_stage_changes.csv
  Q6diag_PCORR_actual_node_changes.csv
  Q6diag_pressure_enforcement_changes.csv
  Q6diag_near_exterior_GLL.csv
  Q6diag_stage38_SEM_Lamb_rings.csv
  Q6diag_validation.json
  Figure_Q6_cage_velocity_RMS_vs_step.png
  Figure_Q6_inside_GLL_speed_vs_step.png
  Figure_Q6_pressure_cage_gaugefree_vs_step.png
  Figure_Q6_PCORR_delta_cage_vs_step.png
```

Interpretation:

1. **Cage map:** Exact in-memory integer masks and element-local global IDs recorded at `PRE_PLAN3`, so the prior P10 offline-candidate mismatch cannot contaminate P6 map analysis.
2. **Correction test:** Join identical actual GLL nodes between `PCORR_BEFORE` and `PCORR_AFTER`. Nonzero delta proves the correction changed that velocity at the corresponding stage; final `POST_PLAN3` and original Stage37 should also be checked.
3. **Interior:** Nonzero SEM speed at `s<a` describes a numerical extension, not automatically an impermeability violation.
4. **External field:** Near-fluid (`zone=3`) velocities and Stage38 SEM/Lamb differences allow spatial scrutiny. **They cannot by themselves prove that an interior velocity caused exterior contamination.** A controlled solver experiment would be needed for causation.

**Crucial:** Physalis imposes stationary-particle no-slip on its Lamb analytic field; direct SEM polynomial interpolation at `s=a` can be nonzero without establishing a physical leak. This diagnostic assesses cage enforcement and the pressure correction pathway, rather than declaring a leak from SEM trace alone.

## 5. Validation status

- Modified P6 `set.usr`, `core/induct.f`, and `core/bdry.f` passed `gfortran` fixed-form Fortran syntax checks using the uploaded original headers. This is *not* a full Nek5000-linked 64-MPI build.
- The Python analysis passed its unit-level `--self-test`.
- The actual Nek5000 run on 64 MPI ranks and numerical output have **not** been executed locally. Inspect Slurm logs and `Q6diag_validation.json` after cluster execution.
- A full cold-start solver run with heavy output may run slower than the original baseline. This run is a diagnostic, not valid for per-timestep performance benchmarking.

## 6. Solver implementation references

Official Nek5000 `.usr` access: https://nek5000.github.io/NekDoc/problem_setup/usr_file.html

Public NekPhysalis 2D source: https://github.com/jungyun-kim-uf/NekPhysalis/tree/main/nek5000-2d

The supplied archive, not a later public commit, is the source of truth for *this* diagnostic copy. All three modified files are included and original source diffs are provided as `DIAGNOSTIC_CHANGES.patch`.
