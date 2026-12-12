# Nekphysalis_stage05_N-test_Q1200_A03consistent

Eight independent N=1..8 cases, Re100, U6400, P6, GL64, q/a=1.20, CV radius/a=1.20 (GL128), S1/S1 Uout/Pin mode 1008. BDF2 dt=5e-5, 20000 steps, writeInterval=4000; FP64 X/U/P at t=.2,.4,.6,.8,1.0. 32 ranks each, default account/QoS/partition, 4 h walltime. No change to A03 core. No templates. All set.usr included.

Source: Stage01 h1.00_U06400/set.usr Git blob f07f52893879c01d2126999a8fcf616d1209bfcd, commit f61d44831a84ef06d1489ec9ef0f6b29122b2436; exact source hash verified locally. A03 tree d714ef4b7903f39766c01fa5172ba90a31185f71. Changed only 4 active harmonic loops, two sampling radius assignments, two explanatory comments, and disabled inapplicable manufactured n3/n4 startup tests (N1/2 neither; N3 n3 only; N4–8 both). Storage loops remain 8. Legacy lmax/pnmax/zp_lmax=3, zero legacy n4 scales, stage37 history/cage audit and output policy preserved. No claims of high-mode selftest or physical convergence. Fixed 1.30 evaluation-grid radii in disabled sampling diagnostics unchanged. SIZE, STAGE12, set.box match exact Stage01 blobs. set.par from prior Stage05 (dt and end-time/output matched to P6 p-test). Core and helper scripts fetched from read-only pinned local Git objects during preparation; each blob checked. A03 core not bundled.

```bash
sha256sum -c PACKAGE_SHA256SUMS.txt
python3 prepare_cases.py --repo /blue/bala1s/jungyun.kim/NekPhysalis_GitHub
bash submit_all.sh --dry-run
bash submit_all.sh
```

Use fresh directories; no old run output copied. Run `python3 monitor_nsweep.py`, `python3 summarize_nsweep.py` (legacy BF Cd reference, not independently revalidated), `python3 collect_results.py` (add --fields for field data). A four-hour limit may terminate unfinished cases; RUN_COMPLETE only checks fields, not accuracy. HPC compile/link and physical stability untested. The prior U13-based Q1140 package is not strictly the same user-source family; compare Q1140 and Q1200 from these new sibling packages to isolate q. Both CV radii follow q, so CV drag sensitivity includes diagnostic location sensitivity. For an independent matched CV comparison, postprocess at a common radius; unsteady storage needs suitable temporal resolution.
