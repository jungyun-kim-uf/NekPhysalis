# Stage10M — experimental global pressure/operator consistency

## Evidence and scope
Stage10L full runs were all complete but no modified branch improved wall slip and wall momentum compatibility together. Stage10M is a *negative-screen/short global research branch*, not a production solution. Local mature-state pressure errors increase severely. Do not submit 40000 steps before analyzing the short run. Production remains 9R.

Five independent cases, each 32 MPI ranks, one node, no array/dependency/account/QOS/partition. No edits to existing directories. P8/P8, HN5, original mesh, beta=.01, dt=2e-5; original coefficient extraction and analytical target/force routines preserved. No extra .rea/.par parameters. Modified operators active from step 1 (no ramp); startup response is part of test. M1 is local-only isolation, not a sixth HPC job.

## Formulation
G and K are hybrid operators (native outside the two cut elements; physical fluid integration on those two elements). M2 pairs pressure K and volume G transpose with momentum G; M3 additionally modifies implicit vector-Laplacian stiffness, with analytical normal viscous flux; native mass and legacy curl-curl remain. M4 replaces the pressure increment RHS by provisional Helmholtz velocity continuity, with external flux handled and zero analytic sphere normal target. The pressure operator blends masked mass Schur and cut K, theta=.10 (fixed experimental numerical regularization, not calibrated physics). M5 also subtracts cut analytical interpolation weak defect (from existing ghost map and original Lamb solution; no BF fitting). M4/M5 do not solve an exact Helmholtz Schur or monolithic system. Existing pressure preconditioner remains; global stability/coercivity and MPI collectives are not verified. Neither field overwrite nor independent trace constraints are added.

## Execution (from existing research work root)
```bash
sha256sum -c Stage10M_SHA256.txt
unzip -n Stage10M.zip
python3 -c 'import numpy,scipy'
bash Stage10M/submit_32.sh ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL ORIGINAL_PHYSALIS_10M_SHORT32_NEW 1000
cat ORIGINAL_PHYSALIS_10M_SHORT32_NEW/jobs.txt
squeue -u "$USER"
```
The baseline directory must contain the original verified 9R inputs, BF reference and baseline metadata. Do not use a modified L case as baseline. The script refuses existing output directories; if submission stops midway, check jobs.txt before any new submission. Do not submit more than five cases at a time. The optional 40000 step argument is supported but not recommended with current negative preflight. No new capture is needed for the CFD. Existing shared build lock is retained.

## Postprocessing
```bash
python3 Stage10M/audit_M.py --root ORIGINAL_PHYSALIS_10M_SHORT32_NEW --out ORIGINAL_PHYSALIS_10M_SHORT32_NEW/stage10m_analysis_$(date +%Y%m%d_%H%M%S)
tar -czf NEKPHYSALIS_STAGE10M_SHORT_RESULTS.tar.gz --exclude='.nek_qh' --exclude='obj' --exclude='nek5000' ORIGINAL_PHYSALIS_10M_SHORT32_NEW
gzip -t NEKPHYSALIS_STAGE10M_SHORT_RESULTS.tar.gz
sha256sum NEKPHYSALIS_STAGE10M_SHORT_RESULTS.tar.gz
```
Archive partial failures too; no need to rerun them blindly. Review runtime and all residual histories, raw surface maxima/RMS, patch strong divergence, native/hybrid/physical weak continuity separately, wall compatibility, coefficient feedback. Compare only matched control time. BF only t=.4 and stored common-grid BF data; the original BF binary is not available. BF coordinates are used exactly if they match regenerated nodes within 1e-12; independent NumPy quadrature generation can differ at roundoff. Do not equate residual gate with promotion.

## Validation files
- Stage10L_full_audit_original.json: archived audit (not a newly independent BF computation)
- validation_M.json: raw L checkpoint reread, manifest results, object compilation and baseline audit.
- mature_preflight_Q48_final.json: local one-step 10J actual mature-state forcing and masks. Not global CFD. M1 mechanistic control; M4/M5 pressure errors are very large. 
- SMX_operator_preflight_Q48.json: generated operators, algebraic tests.
- discarded_native_acceleration_schur_Q48.json: earlier rejected predictor variant; not current M4/M5.
- baseline_audit_recheck.json: actual baseline audit rerun; other cases intentionally missing in this test.
- preflight_M.py: optional offline reproducibility code using prior actual data; inspect --help.

Actual gfortran object compilation was done against archived headers, including patched set.usr, PLAN4 and hmholtz; MPI linking and execution were not performed. Local tests use available resources, not 32 MPI ranks. The HPC scripts allocate 32 ranks each. Q48 is not a complete quadrature convergence study for new formulation. All candidates need actual coupled validation; do not infer convergence from algebraic residual alone.

References: https://nek5000.github.io/NekDoc/theory.html ; https://nek5000.github.io/NekDoc/appendix.html ; https://github.com/Nek5000/Nek5000/blob/master/core/plan4.f ; https://github.com/Nek5000/Nek5000/blob/master/core/hmholtz.f . Actual patches use archived private source, not upstream replacement.
