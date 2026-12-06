# Stage15U P8 efficiency candidate (not final PNPN)

A modified **real** Stage15U P8/P6 continuation code. Preserves the same
frozen matrix/analytical solution, time step 2e-5 s, BDF2, physical and
linear acceptance gates. No changes to original exact surface monitor,
history evaluation, harmonic order, or physical formulation.

## Changes
- exact `patch_to_outer`: only evaluates elements with trace injection;
  both GS operations and masks unchanged.
- CGS2 batched global dot products (legacy double MGS available).
- Warm start and eight image-space recycling directions with true-residual
  selection, for this fixed BDF2 matrix only.
- Group local matrix-bank multiplication; cache Schwarz weights.
- Lower block-triangular preconditioner option: four instead of eight inner
  solves per FGMRES iteration, with original operator/residual intact.
- Production build uses -O3 -march=native -fno-fast-math, without bounds
  checking by default. CHECK_BOUNDS=1 enables checked MPI compilation.
- Time each step and major function groups; retain exact physical monitoring.

## One allocation, automatic comparative test and guarded continuation
All modes use the same 32 ranks, same build, same fixed timestep and exact
restart; each advances 12 steps (BENCH_STEPS=6..50 supported).
`legacy`: original preconditioner and orthogonalization; includes timings.
`exact`: original 8-solve preconditioner with sparse action, grouping and
CGS2/recycling. `triangular`: approximate 4-solve preconditioner with the same
original full operator and acceptance.
Each benchmark writes its last 3 accepted states. Compare original solver
gates, physical monitors, CFL and raw coefficient/exterior state differences.
For overlapping times, compare to original Job 54440861 monitor CSV too.
Choose the fastest successful optimized mode only if speedup >=1.10 and
a conservative estimate fits the remaining 4-day allocation (20% margin
and 1800 s reserve). Otherwise exit code 2, keep data, no long run.
If it passes, continue from the selected benchmark's checkpoint to step 40000.
The decision is conditional on observed early performance; it cannot
guarantee long-time runtime or convergence. A later gate failure aborts.
This is a **same-discretization regression**, not BF validation. Raw state
norms are not physical velocity L2 norms. Proposed regression thresholds
are listed in select_candidate.py. Do not weaken them merely to force a pass.
The legacy/optimized modes share the production compilation flags, so their
timing ratio measures algorithm changes on that node; the old job's 20.33 s
includes other costs. No U20-level speedup is claimed.

## Run
From the parent stage directory on HPC:
    unzip NekPhysalis_Stage15U_P8_fast.zip
    cd NekPhysalis_Stage15U_P8_fast
    unset SLURM_ACCOUNT SBATCH_ACCOUNT SBATCH_PARTITION SBATCH_QOS
    bash submit_p8.sh

The default is the original Stage15U Step 124 restart. No new input binaries
are bundled; the existing Stage15ST and Stage14Q_MPI_trajectory_gate paths,
their SHA manifests, actual GSLIB and the audited three restart states are
required. The script fails closed if anything is missing.
If the old FULL run has an audited Step 1000 checkpoint and you wish to
compare there instead:
    bash submit_p8.sh ../NekPhysalis_P8_fullrun_candidate/results_p8_54440861 1000
Do not submit both simultaneously in the same package. Existing job records
are never deleted automatically. There is no automatic cancellation of the old job.
BENCH_ONLY=1 prevents continuation even if the gate passes.

## Inspect/postprocess/pack
    JOB_ID=$(cut -d';' -f1 submitted_job.txt)
    squeue -j "$JOB_ID"
    tail -f "full_p8_${JOB_ID}.out"
    python3 postprocess_all.py "$JOB_ID"
    bash collect_p8.sh "$JOB_ID"
The postprocess script uses snapshots and supports active or rejected jobs.
Results: selection.json; physical_history.csv; timing_profile.csv; raw
surface CSV; performance/surface plots. `pressure_map_rms`/traction map
are gauge-normalized map norms, not BF errors.
The compression script packages benchmark logs, source, Slurm records and
postprocessing. Add `--full` for audited production checkpoint milestones
(separate archives). The lightweight archive does not include rank binary
states; those must remain on HPC.

## Local verification
    bash run_kernel_tests.sh
Serial stub only, bounds/FPE checks; see tests.log. Actual MPI fixture and
native MPI compiler are not present in the authoring environment.
No new Re100 CFD time step or real MPI speedup has been measured locally.
The Stage15U source is a fixed continuous P8/P6 standalone solver. A-Z probes,
BF L2 and native PNPN P3--P24 remain to be integrated; see NATIVE_PNPN_PORT.md.
