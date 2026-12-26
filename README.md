# Numerical experiment code — supplementary material

Code and data for the numerical experiments in *Subsampled Generalized
Nystrom Methods for Low-Rank Approximation of Nonsymmetric Matrices: A
Unified Framework and Error Analysis* (v12 manuscript). The repository is
organised into three independent blocks, matching the three delivery
packages. Each block has its own `README.md` with the detailed description.

## Repository layout

| Directory | Manuscript part | Origin | Main language |
|---|---|---|---|
| `01_section5_original_experiments/` | Section 5, "Numerical experiments": accuracy/cost, singular-vector heatmaps, principal angles, DEIM-CUR, image reconstruction | Original MATLAB working scripts (`~/Documents/MATLAB/GN-c、/` and `~/WorkBuddy/2026-12-04-16-43-51/`) | MATLAB |
| `02_appendixA_orientation_reproducibility/` | Appendix A, "Sketch orientation": tall/wide duality, accuracy-efficiency trade-off, cost table `tab:cost` | `AppendixA_orientation_reproducibility.zip` | MATLAB + notes |
| `03_section4_7_error_analysis_reproducibility/` | Section 4.7, "Fixed-sample illustrations of the error analysis": conditional bounds, Gram identity, attainment, tail experiment | `Section4.7_reproducibility.zip` | MATLAB + Python |

Blocks 2 and 3 are byte-for-byte copies of the two delivered ZIP contents;
block 1 is assembled from the seven original scripts plus the two helper
files that were missing from their source folders.

## Requirements

- MATLAB R2022a (9.12), double precision. `camera1.m` in block 1 also needs
  the Image Processing Toolbox. Recorded runs were made on a four-core
  2.3 GHz Intel Core i7 MacBook Pro.
- Python 3.12 with NumPy, SciPy and Matplotlib for the verification scripts
  in block 3. Install with `pip install -r requirements.txt` and run with
  `OPENBLAS_NUM_THREADS=1`.
- No network access, external data service or compiled extension is needed
  by any script.

## Quick start

```matlab
% Block 1 (from 01_section5_original_experiments/)
gncw1
exp_DEIM_CUR_repeated
camera1
```

```sh
# Block 2 (from 02_appendixA_orientation_reproducibility/matlab/)
matlab -batch "exp_gN_vs_rSVD"

# Block 3 (from 03_section4_7_error_analysis_reproducibility/)
cd checks
OPENBLAS_NUM_THREADS=1 python3 verify.py
OPENBLAS_NUM_THREADS=1 python3 independent.py
OPENBLAS_NUM_THREADS=1 python3 moments.py
```

```matlab
% Block 3, MATLAB side
cd matlab
gn_selftest
run_all('quick')
cd ../section47
fixedpilot_replay('.')
```

See each block's `README.md` for seeds, exact parameters and which outputs
are overwritten by a rerun.

## Reproducibility notes

- Seed conventions differ by experiment: block 1 uses `rng(42)` for the
  test matrices and `seed0=1000` (trial `r` uses `1000+r-1`) in the
  repeated-sketch DEIM-CUR driver; block 2 uses `rng(20261201)`; block 3
  uses `rng(20261222,'twister')` for MATLAB and `default_rng(73129)` /
  `default_rng(28643)` for Python. Each block is a separate experiment
  generation; do not mix seeds across them.
- Block 3 contains two parameter generations: `checks/` uses the earlier
  set `r=32, n=64, k=5, s=8`, while the manuscript's `tab:fixedpilot` uses
  `r=40, n=120, k=6, l=4, s=10` and is replayed by
  `section47/fixedpilot_replay.m`. Two distinct `diagnostics.pdf` files
  exist for the same reason. See `03_.../README.md`.
- The `legacy*.pdf` figures were cropped from the uploaded manuscript PDFs;
  original EPS files, figure source data and historical trial logs were not
  part of the uploaded bundles. The shipped drivers reproduce the same
  experimental designs, not bitwise identical bitmaps; timing figures are
  machine dependent.
- Large historical assets (`.fig` files up to 426 MB, MATLAB autosaves,
  `test_matrices_*.mat` caches) are deliberately excluded from this
  repository.

## Run check summary (2026-12-27, MATLAB R2022a)

Static syntax check: 0 errors in all seven original scripts. Smoke runs at
reduced dimensions: 6 of 7 succeeded; `gncw16.m` needs the one-line
`TickLabelInterpreter` fix shipped in
`01_section5_original_experiments/patches/` (verified to fix the run).
The appendix A driver was replayed end-to-end (exit 0, 77 s), and the
block-3 MATLAB replay reproduces `tab:fixedpilot`. Full-scale runs of the
Section 5 scripts were not re-executed; the manuscript reports the
previously recorded runs.

The three Python checks in block 3 were inspected but not re-executed on
the preparation machine because SciPy and Matplotlib are not installed
there; they are listed in `requirements.txt`. Their recorded outputs
(`pilot.csv`, `draws.csv`, `moments.csv`, `quantiles.csv`,
`diagnostics.pdf`) are shipped with the checks.
