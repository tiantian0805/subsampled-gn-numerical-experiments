# Reproducibility package for Appendix A (Sketch orientation)

This package collects the numerical code and the accompanying notes for the
orientation experiment in the first appendix section of
`Subsampled_Generalized_Nystrom_revised_annotated_v12.tex`
(`\section{Sketch orientation}`, lines 1946--2002).

## Contents

| Path | What it is |
|---|---|
| `matlab/exp_gN_vs_rSVD.m` | Self-contained MATLAB driver (version 3), the main code of the experiment. Unmodified. |
| `historical/exp_gN_vs_rSVD_v2.m` | Earlier version 2 of the same driver, kept for comparison. |
| `notes/figure_notes_EN.md`, `figure_notes_ZH.md`, `figure_notes_EN.tex`, `figure_notes_EN.pdf` | Full experimental protocol, LaTeX captions, results and reproducibility notes (English and Chinese). |
| `notes/v7_source_README.md` | README of the uploaded v7 LaTeX source bundle; states the provenance of `legacy*.pdf`. |
| `figures/legacy7.pdf`, `figures/legacy8.pdf` | Copies of the two figures used in Appendix A. |
| `run/` | Output of one replay of the driver on MATLAB R2022a (2026-12-27, 77 s): three PNG figures and the console log `run_log.txt`. |
| `CODE_MAP.md` | Chinese, sentence-by-sentence map from Appendix A to code locations, parameters and outputs. |

## Running the code

The driver has no external data dependencies (15 local functions, no input
files). From the `matlab/` directory:

```
matlab -batch "exp_gN_vs_rSVD"
```

or simply run `exp_gN_vs_rSVD` in the MATLAB command window. It uses
`rng(20261201)` (Octave branch: `rand('state',20261201)`), writes three PNG
files into `figs_gN/` in the current directory, and prints the E0--E4 tables
and the summary verdict to the console. A full run takes a few minutes on a
laptop; reduce `cfg.nTrial` for a quick pass.

Configuration (lines 133--142 of the driver):
`mTall = 4000`, `nTall = 100`, `k = 10`, `ells = [2 5 10]`,
`nTrial = 15`, `nTrialE3 = 8`, `pSpike = 10`,
`ratios = [1 2 5 10 20 40]`.

## What is reproduced

- `Fig1_accuracy_efficiency.png` (ell = 10): 2x2 panels (a) accuracy,
  (b) theoretical dominant cost, (c) measured algorithm time,
  (d) accuracy--cost trade-off. These are the four panels of
  `figures/legacy7.pdf`, i.e. Figure `fig:accuracy-efficiency` of Appendix A.
- The E4 cost table `print_cost_table` reproduces Table `tab:cost`
  (rSVD q=0: 2 products/1 QR; rSVD q=1: 4/3; gNc/gNr: 3/2 with an s x s
  pseudoinverse), and the E0 checks verify the transpose duality stated at
  the start of Appendix A.
- `Fig2_subsample_coherence.png` supplies the uniform-subsampling and
  coherence discussion in the closing paragraph of Appendix A.
- `Fig3_aspect_ratio.png` corresponds to the archived orientation experiment
  (`ifarchival`, `figures/legacy8.pdf`), which the manuscript explicitly
  flags as requiring revalidation.

## Replay result

The driver was executed once on MATLAB R2022a with `-batch`
(`cd matlab; matlab -batch "exp_gN_vs_rSVD"`), exit status 0, about 77 s.
E0 identities: F1 = 1.046e-15 / 8.960e-16, F2 = 4.009e-15, F3 = 0.658
(rSVD is not dual), F5 = F6 = 0. The E1/E2 tables, E3 sweep, E4 cost table
and the summary verdict in `run/run_log.txt` agree with the descriptions in
`notes/figure_notes_EN.md`. `run/Fig1_accuracy_efficiency.png` has the same
four panels as `figures/legacy7.pdf`.

The log also contains MATLAB warnings "更新 Text 时出错 / 字符串标量或字符向量必须具备有效的解释器语法"
traceable to `saveas`/`print` when rendering titles that contain `\ell`.
These are text-interpreter warnings about the (a)/(c) titles and the Figure 2
axis label only; they do not affect the numbers, the tables or the figure
bodies, and all three PNGs were written. Timing figures are machine dependent
and are not expected to match the cropped historical figure exactly.

## Provenance caveat

`notes/v7_source_README.md` records that `legacy1.pdf`--`legacy8.pdf` were
cropped from the pages of the uploaded v7 PDF; the original EPS files, figure
source data and historical trial logs were **not** in the uploaded bundle.
Consequently the driver here is a reproducible implementation of the same
experimental design (same matrices, spectra, widths, trials and cost model)
that regenerates equivalent figures; it is not the original plotting script
that produced the cropped PDF bitmaps. Do not treat the PNGs in `run/` as
bitwise replacements for `legacy7.pdf`. An older, separate set of `.fig`/`.eps`
files exists under
`~/Desktop/26:10:15.../figures/` (September--October 2026); it is not included
here because it belongs to an earlier figure generation and one member is
426 MB. See `CODE_MAP.md` for the full list of paths and versions.
