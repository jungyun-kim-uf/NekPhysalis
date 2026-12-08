# NekPhysalis_Stage_002 — low-P add-on

This is an additive package for the already submitted Stage002, not Stage003 or a new formulation. Extract inside the existing `NekPhysalis_Stage_002_analytic_continuation_gate` directory. It adds only `lowP_addon/`; original P12/P16 cases, scripts, audit outputs and source remain unchanged. Five extension cases P3, P5, P6, P8, P10, same P12 source/continuation kernel, U6400 mesh, HN3, GL48, q/a=1.14, S1/S1, native PN/PN-2, BDF2 dt=2e-5, 1000 steps, writeInterval=250, 32 MPI ranks, unchanged pressure/velocity tolerances. Only polynomial dimensions change. Same case-local STAGE12 and shared verified private core. No new rigid runs at these five P; cannot use unmatched-time old steady U20 results as paired transient controls.

## Run

With the existing Stage002 directory as current working directory, and the `.tar.gz` and `.sha256` files uploaded there:

```
sha256sum -c NekPhysalis_Stage_002_lowP_addon.tar.gz.sha256
tar -xzf NekPhysalis_Stage_002_lowP_addon.tar.gz
(cd lowP_addon && sha256sum -c SHA256SUMS.txt)
bash lowP_addon/submit_lowP.sh
```

Use the existing working Python environment. REPO and NEK_BASE defaults match the previously verified user paths. The script validates the existing prepared P12 extension source against the pinned Git commit and exact kernel, the original shared core SHA256 manifest, case-local STAGE12, mesh, set.par and verified postprocessor. It generates fresh cases and their manifest. One Slurm array (0-4%5) is submitted, afterany dependency on active original P12/P16 jobs detected by working directory, so the new five probes start after the original four complete. No duplicate audit, no account/QoS/partition. Inspect `squeue -u "$USER"`. If preparation succeeds but sbatch rejects, correct the reported issue and run `bash lowP_addon/submit_lowP.sh --existing` only when no array was submitted. The job-ID ledger prevents ordinary duplicate submissions. Do not delete running cases or ledger.

After original and added jobs complete, including failures:

```
bash lowP_addon/collect_all_002.sh
```

Upload `NekPhysalis_Stage_002_allP_probe_results_*.tar.gz` and matching `.sha256`. Includes original audit results, all nine CFD case logs/metrics, source, paired P12/P16 comparisons, manifests. Raw native checkpoints remain on HPC. Existing `collect.sh` covers only original four probes; use new combined collector.

## Provenance and limits

GitHub main refreshed at `238b947e15d144fbf0eae413d97a657f36bcdbcc`. P03/P05/P06/P08/P10/P12 all share `set.usr` blob `d1f717fa4e34633820588241993e1f73a209ec0b`, `set.par` `48bbe13947e2742fbd2747865e9e305d3974eb8e`, mesh `set.re2` `664ed46dd97e01fc901bb3d95565462baef2bffc`, `set.ma2` `8c840e1b55bbb489a84157196f9c7044ed6fcc5d`, core `induct.f` `f4cf056d771c2cc97be690b87e0d74292335bc2d`, `navier1.f` `39a273b7fbdb05aaa2b6f109a60bc6767170c8ee`. Source: https://github.com/jungyun-kim-uf/NekPhysalis/tree/238b947e15d144fbf0eae413d97a657f36bcdbcc/nek5000-2d/PnPn-2/verification/U20_spectral_convergence . Kernel SHA256 `1e69c8af941987265649a1e7a067f9e1beba4ddcca7f09a3e1884030b0ca2173` unchanged. Python/Bash syntax and mocked generation/manifest/overwrite guard tested locally; actual Nek MPI build and Slurm integration not run here. Cold-start feasibility, not steady no-slip or BF spectral convergence. Low-P frozen local tests already indicate potential degradation; do not infer success from completion. Pressure formulation unchanged. Existing checklist remains authoritative.
