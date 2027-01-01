# NekPhysalis_TrackD05_FillAll_post_r2

Postprocess-only package. It reads finished case directories and never changes them.
It fills the blank values in TrackD05_PaperA_all_values.xlsx.

## What each case gets (FILL_OUT/<case>/)

| File | What it holds | Code it uses |
|---|---|---|
| surface.csv | En/Et RMS & max, Qnet, Qabs | field_tools.surface (same as the packages) |
| regional_residuals.csv | Strong div + momentum, BDF2 at t=1, for near_1_1p3, shell_1p3_2 and shell_2_5 | corrected_momentum.common_momentum (same as `postprocess.py --strong-residual`) |
| gll_momentum.csv | Strong momentum at GLL/GLJ nodes, BDF2 | compute() copied verbatim from postprocess_gll.py |
| native_divergence.csv | Native PN/PN-2 continuity residual (OPDIV·BM2INV) | native_rc.py |

## native_rc.py

native_rc.py reproduces Nek's OPDIV on affine axisymmetric meshes.
- It was checked against an in-run Nek audit (case E h050, smoke run).
- All 10 regions agree to about 1e-11 relative.
- For decks with a pressure cage (A–D, E), the retained/excluded rows are omitted, because they depend on the native pressure-cage mask.

## Native momentum Rm

Native Rm (in-run, E and F only) cannot be computed afterwards from the saved files.
Its EXT3 convective term needs u at step N-3, and only N-2 and N-1 are saved.

## Run

```
python3 find_cases.py /blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run   # writes chosen.txt, manifest.csv
sbatch fill.slurm                                                          # or: NJOBS=8 bash run_fill.sh
```

- Send back FILL_OUT.tar.gz.
- Re-running skips cases that already have FILL_COMPLETE.json.
