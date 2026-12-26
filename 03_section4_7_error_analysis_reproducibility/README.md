# Reproducibility package for Section 4.7

This folder collects the code and data behind the numerical illustrations in
Section 4.7 ("Fixed-sample illustrations of the error analysis") of v12, plus
the surrounding MATLAB/Python experiment code from the `gN_v7_MATLAB.zip`
upload. It is intended as the supplementary material that the manuscript
currently refers to only by bare function names (`gn_family`, `gn_metrics`,
`gn_bounds`) and by the phrase "in NumPy".

## Layout

| Path | Content |
|---|---|
| `matlab/` | 17 MATLAB files: `gn_family.m` (shared implementation of Algorithms 3-2--3-5), `gn_metrics.m` (residual diagnostics), `gn_bounds.m` (conditional bounds for column-mode sgN), four method entry points, `run_all.m`, `benchmark.m`, `rank_cases.m`, `plot_diagnostics.m`, selftests and helpers, plus `matlab/README.md` |
| `checks/` | Python/NumPy verification and tail experiments: `verify.py`, `independent.py`, `moments.py`; raw `draws.csv`, `moments.csv`, `pilot.csv`, `quantiles.csv`; `fixture.mat`, `results.txt`, `replay.txt`; older `diagnostics.pdf/png`; plus `checks/README.md` |
| `section47/` | New: `fixedpilot_replay.m`, a MATLAB script that rebuilds Table `tab:fixedpilot` at the parameters stated in Section 4.7, and its README |
| `CODE_MAP.md` | Chinese, sentence-by-sentence map from Section 4.7 to files, commands, environments and seeds |
| `REVIEW_Section4.7.md` | Chinese, a detailed review of the subsection: correctness, completeness, rigour and redundancy, with suggested replacement text |

## Environments

- MATLAB: R2022a (9.12.0.2327980, Update 7), double precision, `rng(20261222,'twister')`.
- Python: 3.12, NumPy 2.3.5, SciPy 1.17.0, Matplotlib; `np.random.default_rng(73129)` in `verify.py`, `default_rng(28643)` in `moments.py`; run with `OPENBLAS_NUM_THREADS=1`.
- The delivery folder name contains a colon, which is MATLAB's `pathsep` on macOS. `fixedpilot_replay.m` therefore changes the current folder to `../matlab` instead of calling `addpath`.

## Quick start

```sh
cd checks
OPENBLAS_NUM_THREADS=1 python3 verify.py
OPENBLAS_NUM_THREADS=1 python3 independent.py
OPENBLAS_NUM_THREADS=1 python3 moments.py
```

```matlab
cd matlab
gn_selftest
run_all('quick')
run_all('paper')
```

```matlab
cd section47
fixedpilot_replay('.')     % writes fixedpilot_replay.csv
```

Scripts overwrite same-named outputs in their own folder; work on a copy if
the shipped CSVs and figures must be preserved.

## Important: two parameter generations and two environments

1. The data in `checks/` use the **earlier** parameter set $r=32, n=64,
   $k=5, s=8$, $t=12,24,48,63$, with `default_rng(73129)`. The manuscript's
   Table `tab:fixedpilot` uses $r=40, n=120, k=6, \ell=4, s=10$,
   $t=12,24,48,90,119$ with 512 draws and seed 20261222. `fixture.mat`,
   `pilot.csv` and `replay.txt` therefore do **not** replay the current table;
   use `section47/fixedpilot_replay.m` for that.
2. Those two READMEs describe the v7 upload only. The main table of Section 4.7
   **is** a MATLAB computation: `section47/fixedpilot_replay.m` reproduces every
   entry (including the spectral means, spectral bounds and defect bounds) with
   `rng(20261222,'twister')`. The Python programs cover the independent checks,
   the endpoint/rank-loss constructions and the tail experiment. This division
   should be stated in the manuscript or the supplement; see
   `REVIEW_Section4.7.md`.
3. Two different `diagnostics.pdf` files exist: `checks/diagnostics.pdf`
   ($t=12,24,48,63$, produced by `moments.py`) and the delivered
   `../../diagnostics.pdf` ($t=12,24,48,90,119$, panel (a) recomputed for the
   current table). Do not mix them.

No file in this package was altered with respect to the uploaded
`gN_v7_MATLAB.zip`; only the `section47/` script and the three Markdown
documents are new.
