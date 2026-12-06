Stage10E: coefficient-linear interior target map design (P8/HN5)
=================================================================
This is an OFFLINE local matrix study, not a Nek5000 CFD run. It does not
change 9R, 10D, the original Lamb solution, extraction rule, masks, or core
source. Each of five independent Slurm array tasks requests 32 CPU cores
from the default account/QoS/partition (up to five concurrent tasks).
No MPI solver steps; 10 independent basis fit workers followed by 32
evaluation workers per case. Python 3 + NumPy + SciPy are required.

From the original run directory:
  unzip -n Stage10E.zip
  python3 Stage10E/Stage10E.py prepare \
    --previous ORIGINAL_PHYSALIS_10D_NATIVE32 \
    --bf ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL/bf_reference_t0p4.npz \
    --out ORIGINAL_PHYSALIS_10E_MAP32
  python3 Stage10E/Stage10E.py check --out ORIGINAL_PHYSALIS_10E_MAP32
  bash Stage10E/submit_Stage10E.sh ORIGINAL_PHYSALIS_10E_MAP32
After all five jobs finish:
  python3 Stage10E/Stage10E.py analyze --out ORIGINAL_PHYSALIS_10E_MAP32
  python3 Stage10E/Stage10E.py collect \
    --out ORIGINAL_PHYSALIS_10E_MAP32 \
    --archive NEKPHYSALIS_STAGE10E_RESULTS.tar.gz

The previous input must be the completed 10D directory including raw
P8_D_NATIVE/td_rows_rank*.dat, TD_native_fields.npz, TD_preflight.json,
TD_audit.json and 10D completion markers. --bf is optional; if supplied,
the archived reference hash must match. All paths may be absolute.
For retry use a new output directory. No overwrite of old runs.

Cases:
 E1_U_ONLY    ghost velocity support, 128 components
 E2_P_CORE    interior core pressure, 75 nodes, cage fixed
 E3_UP_CORE   joint velocity/core pressure, cage fixed
 E4_UP_ALL    joint velocity/core/cage pressure; cage mean anchored
 E5_UP_SOLVED same support as E4, but objective and caps include steady
              solved response as well as target field.

Design variables are linear maps of 10 HN5 coefficients. Training only
uses 10 independent unit modes (100 times each basis). Actual snapshots
and BF are not training data. Budgets: mass-norm velocity change <=25%
of baseline ghost norm, pressure change <=100% of baseline interior
pressure norm, per mode. These are explicit exploratory design decisions.
Training constraints preserve target errors with 1e-6 relative slack
(subject to numerical floors); E5 also preserves steady solved errors.
A feasible descent from an iteration-limited optimization is retained
but not called a certified optimum. See each basis JSON.

Evaluation: 10 training basis controls + classical + combined HN5 +
18 deterministic synthetic mixtures + actual t=0.4 and 0.8. Steady
native masked BVP is decoupled zero-source pressure then viscous response,
NOT monolithic incompressible Stokes. Actual snapshot perturbations use
frozen pressure RHS, outer values and BDF2 Helmholtz; not a CFD time step.
The additional affine frozen fixed-point diagnostic re-equilibrates
coefficients with (I-J)^-1 under the SAME frozen assumptions. Its machine
precision extraction closure is by construction, not nonlinear stability.

Promotion screen is conservative: target/steady held-out caps, frozen
loop stability/amplification, and actual fixed-coefficient metrics.
No automatic production modification or new CFD job is launched.
A failed screen is evidence against that candidate under these tests,
not a proof of infeasibility of every possible map.

verified_local/ contains actual results generated here from the supplied
10D records: 50 basis fits and 160 evaluations, including five candidate
maps, named field snapshots, detailed JSON and the frozen fixed-point
index. These are local Python results, not new HPC or MPI results.
All five original fixed-coefficient promotion screens failed; E5 passed
mixed target/steady and loop tests. Re-running is optional reproducibility,
not needed to establish these same offline results.
