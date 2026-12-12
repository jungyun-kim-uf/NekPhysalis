# Nekphysalis_stage06_GL-test_Q1140

11 GL cases: [4, 8, 12, 16, 24, 32, 40, 48, 64, 96, 128]. Re=100, U6400, P6, N3, S1/S1 Uout/Pin mode 1008, q/a=1.14, CV radius same, dt=5e-5 BDF2, 20000 steps, t=1, FP64 fields every 4000 steps. 32 MPI, default account/QoS/partition, 4 hours.

Exact Stage01 source blob f07f52893879c01d2126999a8fcf616d1209bfcd recovered by reversing the Stage07 Re0100 patch. Stage07 GL48 is unchanged byte-for-byte; other GL cases change only the active quadrature initializer, its size and failure message. Stage38 separate GL64 and CV GL128 remain unchanged. Every SOURCE_DIFF.patch reverses exactly to Stage01. Legacy lmax=3; N3 selftest retained; N4 test skipped.

Core tree d714ef4b7903f39766c01fa5172ba90a31185f71 at commit f61d44831a84ef06d1489ec9ef0f6b29122b2436. Materialized read-only from local Git repository; no core modifications.

Run from extracted directory:
```bash
sha256sum -c PACKAGE_SHA256SUMS.txt
python3 prepare_cases.py --repo /blue/bala1s/jungyun.kim/NekPhysalis_GitHub
bash submit_all.sh --dry-run
bash submit_all.sh
```
Collect: `python3 collect_results.py` or `python3 collect_results.py --fields`. Existing jobs are not cancelled. Full Nek compilation, MPI runs and physical accuracy are not tested locally. Four-hour walltime not guaranteed sufficient.
