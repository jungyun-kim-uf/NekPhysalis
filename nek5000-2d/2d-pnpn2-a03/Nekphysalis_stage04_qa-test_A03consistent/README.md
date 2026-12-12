# Nekphysalis_stage04_qa-test_A03consistent

74 independent q/a cases, N4 GL64 P6 U6400 Re100, S1S1 and S2S2, 32 MPI, 4 h. BDF2 dt=5e-5, 20000 steps, 4000 output interval, t=1.0.

Source commit `f61d44831a84ef06d1489ec9ef0f6b29122b2436`, Stage01 U6400 `set.usr` blob `f07f52893879c01d2126999a8fcf616d1209bfcd` (recovered from prior N4 source and independently checked against GitHub blob). A03 core tree `d714ef4b7903f39766c01fa5172ba90a31185f71`. No core edits. SIZE, STAGE12, set.box verified against Stage01 Git blobs. Each set.usr changes only the cage-mode assignment and two sampling-radius assignments; legacy comments are deliberately left untouched to preserve byte-level reversibility. Inverse substitutions recover the exact Stage01 blob for all 74 cases. The Stage01 CV radius follows q/a (not old Stage04 fixed 1.30). For a controlled comparison of CV drag, use common CV radius postprocessing; transient momentum terms need close-in-time fields. Stage37 diagnostic radial windows remain those of Stage01, not redefined by q. Mode 1008 has A03 free-velocity masking; mode 1023 does not. Do not interpret this as topology-only comparison.

## Run
Extract into a NEW directory. `sha256sum -c PACKAGE_SHA256SUMS.txt` then `python3 prepare_cases.py --repo /blue/bala1s/jungyun.kim/NekPhysalis_GitHub` (pinned commit must be available locally). Then `bash submit_all.sh --dry-run` and `bash submit_all.sh`. No template directory. Existing job submissions are not canceled automatically. Do not submit twice. `python3 monitor_qsweep.py`; `python3 summarize_qsweep.py` (legacy drag summary only; its BF constant is inherited, not independently validated here); `python3 collect_results.py`.

No HPC build or CFD run was performed. 4h limit may interrupt cases. Field completion is not physical validation.
