# 4-field-output edition — Re1 to Re1000

This bundle is based on `ReSweep5_GL32x32_T100_dtFIXED.tar.gz`.
The physical solver, mesh, P6/N3/GL32x32, timestep, number of steps, cage
constraints, and 2 GPU / 2 MPI setup are unchanged.

**Four actual flow-field checkpoints** per successfully completed case:
- at steps ceil(N/4), ceil(N/2), ceil(3N/4), N,
- native output numbering `np3d0.f00000` ... `np3d0.f00003`,
- after successful completion, `np3d0.f00004` is a **symbolic link to
  `np3d0.f00003`** (the final Tconv≈100 field). It is NOT a fifth snapshot.

The v26 native file counter is zero-based. Exactly four physical snapshots
and an actual distinct `f00004` cannot both be achieved without deliberately
skipping/renumbering the standard counter. We keep the standard ParaView
`.nek5000` indexing intact, and provide `f00004` as an alias.

The checkpoint call is an explicit `nrs->writeCheckpoint(time)` in `np3d.udf`.
The `[GENERAL] checkpointInterval = -1` disables automatic periodic checkpoints
so the only checkpoint writes are those four explicitly requested. This
matches the **v26.0** semantics (v26.0 release notes), which differ from
the legacy `parHelp.txt` comment saying `0` writes at the end.

| Re | N | Steps at which fields are written |
|----|------|---------------------------|
| 1 | 12500 | 3125, 6250, 9375, 12500 |
| 10 | 14286 | 3572, 7143, 10715, 14286 |
| 100 | 10000 | 2500, 5000, 7500, 10000 |
| 500 | 18182 | 4546, 9091, 13637, 18182 |
| 1000 | 50000 | 12500, 25000, 37500, 50000 |

**Usage on HiPerGator:**
1. Extract in `nekRS_cases`; the directory name includes `_4FIELDS_2GPU`
   to avoid clobbering previous cases.
2. `cd np3d_P6_GL32x32_Re1to1000_Tconv100_4FIELDS_2GPU`
3. `export NEKRS_PHYSALIS_CORE_HOME=/path/to/the/validated/physalis/install`
4. `python3 verify.py`
5. `bash submit.sh --dry-run`
6. `bash submit.sh --submit`

Do not rerun in a directory containing old `np3d0.f*` output: `run_gpu.slurm`
will refuse to overwrite those data. The symlink is created **only if the
solver finishes and exactly four field files exist**. If Re1000 diverges,
the four final fields will not exist; this is intentional.

To check output after completion:
`ls -lh cases/*/np3d0.f*`
`readlink cases/Uout-S1__Pin-S1__Re0100_GL32x32/np3d0.f00004`

References:
- https://nekrs.readthedocs.io/en/latest/problem_setup/postprocessing.html
- https://nekrs.readthedocs.io/en/latest/problem_setup/case.html
- https://github.com/Nek5000/nekRS/blob/v26.0/doc/parHelp.txt
- https://github.com/Nek5000/nekRS/blob/v26.0/RELEASE.md

--- ORIGINAL PACKAGE NOTES ---

# NekRS Physalis: GL32x32 Re sweep, Tconv=100 FULL RUN

Five independent Re_D=1,10,100,500,1000, 2 GPUs and 2 MPI ranks each.
No dependency; scheduler determines actual concurrency (6 GPUs -> at most 3 simultaneously).
Uniform mesh, P6, N3, q/a=1.20, Uout-S1/Pin-S1, rho=1, mu=0.02.

Re       U_inf    requested dt    actual dt        steps   t_end      U_inf*t/a
1        0.01     0.8             0.8              12500   10000      100
10       0.1      0.07            0.069998600028   14286   1000       100
100      1        0.01            0.01             10000   100        100
500      5        0.0011          0.00109998900011 18182   20         100
1000     10       0.0002          0.0002           50000   10         100

## IMPORTANT
Re1000 at dt=0.0004 previously diverged at step ~64; dt=0.001 previously
completed 500 steps. Thus dt=0.0002 is an **UNVERIFIED HIGH-RISK**
choice, NOT a confirmed fix. Lower dt alone cannot guarantee stability.
Run Re1000 in isolation or check early coefficients and CFL promptly.
Re1 dt=0.8 is only 100-step CFL-tested; assess temporal error before using drag scientifically.
At high Re flow may be unsteady; compare time-averaged drag rather than a single last value.
4-day SLURM time limit and zero checkpointInterval are inherited; a job can time out
without restart output. Plan restart before committing extensive allocation.

## Instructions
cd /blue/bala1s/jungyun.kim/nekRS-master/nekRS_cases
tar -xzf np3d_P6_GL32x32_Re1to1000_Tconv100_FULL_2GPU.tar.gz
cd np3d_P6_GL32x32_Re1to1000_Tconv100_FULL_2GPU
export NEKRS_PHYSALIS_CORE_HOME=/blue/bala1s/jungyun.kim/nekRS-master/nekrs-install/v26.0-physalis-cage100-P-sm89
python3 verify.py
bash submit.sh --dry-run
bash submit.sh --submit
squeue -u "$USER"
cat submitted_jobs.tsv

To submit a single case manually instead of the full sweep:
d="$PWD/cases/Uout-S1__Pin-S1__Re1000_GL32x32"
sbatch --chdir="$d" --export="ALL,NEKRS_PHYSALIS_CORE_HOME=$NEKRS_PHYSALIS_CORE_HOME" "$d/run_gpu.slurm"

Do not re-use previous package paths and do not invoke all cases if a single test is desired.

## Fixed timestep revision

The `dt` values in `np3d.par` are fixed *exactly* to
0.8, 0.07, 0.01, 0.0011 and 0.0002 for Re=1,10,100,500,1000 respectively.
All cases aim for U_inf*t/a=100 using integer steps. Re10 finishes at
100.002 and Re500 at 100.001; these differences are 0.002% and 0.001%.

WARNING: Re1000 previously diverged at dt=0.0004; dt=0.0002 is not
verified stable. Re1 dt=0.8 passed a short CFL test only; time accuracy
needs independent validation.

All five runs request 2 GPU and 2 MPI ranks each, no dependency.
