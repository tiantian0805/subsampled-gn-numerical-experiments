# Block 1 — Original Section 5 experiments (MATLAB)

Original MATLAB scripts behind the recorded figures of Section 5
("Numerical experiments") of the manuscript. These are the historical
working files, kept verbatim; comments inside the `.m` files are in
Chinese. Figures `legacy1.pdf`--`legacy6.pdf` in the manuscript were
exported from the MATLAB figures produced here.

## Scripts and figure mapping

| Script | Experiment | Figure | Main parameters |
|---|---|---|---|
| `gncw1.m` | Accuracy and cost: relative Frobenius/spectral error and elapsed time vs. rank | `fig:1-1` / `legacy1.pdf` | `m=10000, n=3000, k=40:20:200, l=5, t=4k, density=0.025`, `rng(42)` |
| `gncw15.m` | Left singular-vector overlap heatmaps `|W'W_*|` | `fig:2-1` / `legacy2.pdf` | `k=30, l=5, t=350` |
| `gncw16.m` | Right singular-vector overlap heatmaps `|V'V_*|` + timing bar chart | `fig:2-2` / `legacy3.pdf` | `k=30, l=5, t=350` |
| `gncw6.m` | Principal angles (radar display) | `fig:3-1` / `legacy4.pdf` | `k=60, l=5, t=300` |
| `gncw4.m` | DEIM-induced CUR error vs. `t`, single-run version | `fig:4-1` / `legacy5.pdf` | `k=30, l=5`, `t = alpha*(k+l)`, `alpha=2:14` |
| `exp_DEIM_CUR_repeated.m` | DEIM-induced CUR, 20 independent sketches with mean +/- 0.5 s.d. band (the version described in the manuscript) | `fig:4-1` / `legacy5.pdf` | `m=10000, n=2000, k=30, l=10, s=40, alpha=5:14, N_trial=20, seed0=1000`, `rng(42)` |
| `camera1.m` | Image reconstruction: PSNR, SSIM, time | `fig:5-1` / `legacy6.pdf` | `k=80, l=2, t=300`, `rank_list=15:10:80` |
| `generate_test_matrices1.m` | Helper: three sparse-outer-product matrices A1/A2/A3 (fast / medium / slow decay) | — | `m, n, density` |

`results/` holds two recorded outputs of `exp_DEIM_CUR_repeated.m`
(`deim_cur_stats.csv`, `deim_cur_raw_errors.mat`).
`patches/gncw16_ticklabel_fix.patch` is the one-line R2022a compatibility
fix described below.

All scripts build their own test matrices (no external data), and most
embed their own copy of `generate_test_matrices1.m` as a local function;
`gncw4.m` and `exp_DEIM_CUR_repeated.m` call the standalone helper shipped
here.

## Requirements and running

- MATLAB R2022a, double precision; Image Processing Toolbox for
  `camera1.m` (`imread`, `im2double`, `imshow`, `psnr`, `ssim`).
- `camera1.m` reads `$HOME/Desktop/Diff_gear-grayscale.jpg`. Place the
  shipped `Diff_gear-grayscale.jpg` (3840 x 2412) there, or rely on the
  script's synthetic-matrix fallback. The manuscript states a
  `2442 x 3888` matrix for the recorded run, so the shipped JPG is a
  different resolution/crop; recorded PSNR/SSIM/time values correspond to
  the originally used image.
- Run each script from its own folder. Full-scale runs are heavy
  (`10000 x 3000` dense matrices and full SVDs); reduce `m`, `n`, `k`, `t`
  for a quick pass. Only `camera1.m` exports a PNG automatically.

```matlab
gncw1
gncw15
gncw16
gncw6
gncw4
exp_DEIM_CUR_repeated
camera1
```

## Run check (2026-12-27, MATLAB R2022a 9.12 Update 7)

`checkcode` reports 0 syntax messages on all seven scripts. End-to-end
smoke runs with scaled-down parameters succeeded for `gncw1.m`,
`gncw6.m`, `gncw4.m`, `gncw15.m`, `camera1.m` and
`exp_DEIM_CUR_repeated.m`. Findings:

1. `gncw16.m` line 150 uses the non-existent axes property
   `XTickLabelInterpreter`; on R2022a this raises "Unrecognized property
   XTickLabelInterpreter for class Axes". Changing it to
   `TickLabelInterpreter` makes the script finish (verified). Apply
   `patches/gncw16_ticklabel_fix.patch`, or use the same one-line edit.
2. `gncw15.m` / `gncw16.m` emit non-fatal text-interpreter warnings for
   titles containing LaTeX strings; numbers, tables and figure bodies are
   unaffected.
3. `exp_DEIM_CUR_repeated.m` has a stale header comment about per-matrix
   oversampling (2/5/10) and `d_vec=[32,35,40]`; the executed setting is
   `l_vec=[10,10,10]`, i.e. `d=40` for all three matrices.
4. MATLAB's static checker flags the optional `DO_TIMING` block in
   `exp_DEIM_CUR_repeated.m` as unreachable because the flag is a constant
   `false`; this is informational, not an error.

Original source locations: `~/Documents/MATLAB/GN-c、/` (six scripts plus
the image and helper) and `~/WorkBuddy/2026-12-04-16-43-51/`
(`exp_DEIM_CUR_repeated.m`).
