# Stage07 Re validation — A03 consistent, Q1200

Re=1,10,100; Uinf=0.01,0.1,1 cm/s; a=0.005 cm, rho=1, mu=1e-4. U6400 P6 active N3 GL48 q/a=1.20 S1/S1 mode1008 beta=.01; BDF2 dt=5e-5 20000 steps t=1.0; 32 ranks, 4 hours, default account/QoS. Five FP64 X/U/P checkpoints.

Base: Stage01 h1.00_U06400 at f61d44831a84ef06d1489ec9ef0f6b29122b2436, set.usr Git blob f07f52893879c01d2126999a8fcf616d1209bfcd; core tree d714ef4b7903f39766c01fa5172ba90a31185f71. Core is materialized read-only from local Git on HPC. No templates. Each case has SOURCE_DIFF.patch relative to exact Stage01 source. Reverse edits verified byte-identical. Stage38 dormant diagnostic retains GL64 via separate original initializer; active extraction GL48; CV GL128 at q/a=1.20 (Stage01 matched-radius policy, different from older Re package fixed 1.30). N4 selftest skipped; N3 retained. Legacy controls unchanged. Historical comments/labels may still say Re100 or N4, not physical inputs. Stage37 diagnostics preserved. Stage02 actual HPC source not inspected. No compilation or CFD here; 4 hours not guaranteed; t=1 does not establish steady state.

Run:
```
sha256sum -c PACKAGE_SHA256SUMS.txt
python3 prepare_cases.py --repo /blue/bala1s/jungyun.kim/NekPhysalis_GitHub
bash submit_all.sh --dry-run
bash submit_all.sh
python3 collect_results.py --fields
```
Existing runs not modified. Do not submit duplicates.

Q1200 variant: only two sampling-radius assignments and two associated comments changed from Q1140. Fixed Stage38 diagnostic radii retained. All three reverse patches verified against original Stage01 Git blob.
