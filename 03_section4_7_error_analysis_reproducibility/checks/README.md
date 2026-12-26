# Reproducing the new numerical results

The English manuscript reports Python results only for the new experiments. These checks use no external inputs or services. They were run with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib. Use the scripts in a copy of this directory because generated files of the same names are replaced. To preserve numerical reproducibility across machines, the original trial data and a MATLAB input file are included.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 verify.py
OPENBLAS_NUM_THREADS=1 python3 independent.py
OPENBLAS_NUM_THREADS=1 python3 moments.py
~~~

- verify.py uses NumPy default_rng(73129) for the entire script, including deterministic edge checks with random primary draws. Its call order is part of the seed convention. Running pilot() in isolation changes the draws. The program writes pilot.csv, draws.csv and fixture.mat. The saved V and A fix the sign convention used by the QR implementation.
- independent.py reads the saved arrays, solves small systems directly, checks the regression by QR, recomputes the pointwise factor from the SVD of the sampled basis and verifies the paired rank-k inequality on all 2048 sgN/psgN trials. It does not replace the MATLAB runtime check.
- moments.py uses default_rng(28643). It generates 4096 independent sketches for each method and t, computes a batched QR and SVD and checks that every secondary core exceeds the stated numerical threshold. The raw data are in moments.csv and quantiles.csv. The script writes diagnostics.pdf and diagnostics.png after reading draws.csv and pilot.csv.
- pilot.csv contains means and sample standard errors conditional on the displayed sample. Fsq and Esq use the squared Frobenius norm, F2sq and E2sq the squared spectral norm. point is the mean pointwise Gram factor. All refer to width-s outputs. The first panel in the figure uses the quantiles of individual ratios, not a ratio of the two means.
- fixture.mat contains the 32 by 64 matrix A, V, the one-based permutation perm, all sampled primary arrays omega12, omega24, omega48 and omega63, and a matched test at t=24 with O, O0 and the four expected outputs. Use the fixture, not an attempt to match random seeds across languages, when testing numerical agreement.
- Raw CSV values and figures are from the computations in this folder. The historical image, DEIM, sparse-weight and timing results in v7 are not reproduced by these programs.
