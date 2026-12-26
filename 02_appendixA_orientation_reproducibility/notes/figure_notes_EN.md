# Figure notes for the rSVD / gNc / gNr numerical study (journal-ready English)

All figures are produced by `exp_gN_vs_rSVD.m` (MATLAB R2016b+ or Octave,
base functions only). The study now has **three consecutively numbered
figures**: Figure 1 reports accuracy *and* computational efficiency in one
composite, Figure 2 studies uniform subsampling under two coherence
structures, and Figure 3 sweeps the aspect ratio in both directions.
Numbers below were reproduced with an independent NumPy implementation
using identical parameters (MATLAB's RNG differs, so exact digits may shift
by sampling noise; all orderings and magnitudes are stable).

## Common experimental protocol (cite once, before Figure 1)

**Setup paragraph.** All test matrices are synthetic dense matrices
$A = U\,\Sigma V^{\mathsf T}\in\mathbb R^{m\times n}$ with $r=\min(m,n)$
nonzero singular values, Haar-distributed singular vectors, and a controlled
spectrum $\{\sigma_j\}$. Four algorithms are compared, all with
$s=k+\ell$: rSVD with $q=0$ (Alg. 2-1), rSVD with $q=1$ (HMT2011 Alg. 4.4,
re-orthonormalised subspace iteration), gNc (Alg. 3-2, right/column sketch)
and gNr (Alg. 7-1, left/row sketch). The target rank is $k=10$ and the
oversampling parameter is $\ell\in\{2,5,10\}$. Unless stated otherwise the
TALL matrix is $4000\times100$ and the WIDE matrix is its transpose, so both
shapes share exactly the same singular values (matched-pairs design). Two
sketch families are used: standard Gaussian embeddings, and uniform
subsampling without replacement (columns for $\Omega\in\mathbb R^{n\times
s}$, rows for $\Omega\in\mathbb R^{m\times s}$). Accuracy is the relative
rank-$k$ Frobenius error $\|A-\widehat A_k\|_{\mathrm F}/\|A\|_{\mathrm F}$
of the rank-$k$ truncation of each approximation, compared against the
Eckart--Young--Mirsky optimum
$\bigl(\sum_{j>k}\sigma_j^2\bigr)^{1/2}/\|A\|_{\mathrm F}$; subspace quality
is measured by $\sin\theta_{\max}=\|(I-\widehat Q\widehat Q^{\mathsf
T})U_k\|_2$ and its right-sided analogue. Each data point averages 15
independent sketch draws (8 in the aspect-ratio sweep); error bars are one
empirical standard deviation. All approximations are stored in factor form
$LMR$; the explicit $m\times n$ assembly and the SVD used for error and
principal-angle metrics lie outside the timed region, so measured algorithm
time is directly comparable with the flop count. Two algebraic facts are
verified in floating-point arithmetic at machine precision
($\sim10^{-15}$): the pseudo-inverse core of both gN variants is an
orthogonal projector, and $gN_r(A)=gN_c(A^{\mathsf T})^{\mathsf T}$ for both
Gaussian and subsampled sketches, while rSVD is the only method that
violates this transpose duality because it always sketches the columns.

## Test-matrix design: two constructions and why they differ

Figures 1 and 2 deliberately use **different** test-matrix constructions,
because they isolate different variables. Every matrix is
$A=U\,\mathrm{diag}(\sigma)\,V^{\mathsf T}$ with $U,V$ taken from the QR of
a Gaussian matrix (Haar); only the spectrum, the coherence of $U$, and the
sketch family are changed.

| | Figure 1 | Figure 2 |
|---|---|---|
| spectrum | $\sigma_j=10^{-2(j-1)/(r-1)}$, fast exponential (1 to $10^{-2}$) | $\sigma_j=1/j$, slow algebraic with a heavy tail |
| singular subspaces | Haar, fully incoherent | Haar / 12-row scaling / 10 sparse leading directions |
| sketch family | i.i.d. Gaussian | uniform coordinate sampling, without replacement |
| variable isolated | algorithm, iteration count $q$, and cost | coherence structure and the side being sketched |
| question answered | which method is most accurate per flop? | when does the short-side rule become an accuracy statement? |

**Figure 1 (Gaussian, exponential spectrum, incoherent).** The spectrum
decays over two decades and the singular subspaces are Haar, hence fully
incoherent (leverage scores are essentially uniform). This is precisely the
regime in which HMT theory guarantees that a Gaussian embedding recovers the
dominant subspace with overwhelming probability: no coherence effect and no
sampling hit-or-miss can confound the comparison. The only remaining
variables are the algorithm itself and the number of subspace iterations,
which is what makes the $q=0$ versus $q=1$ versus implicit-gN comparison a
fair one. Fast decay also keeps the rank-$k$ tail small, so the ratios
error/optimum cluster near one and the small between-method differences are
visible with low variance across trials. Figure 1 therefore measures
accuracy, cost, and iteration count in isolation.

**Figure 2 (subsampled, algebraic spectrum, coherent).** The spectrum is
changed to the slow algebraic decay $\sigma_j=1/j$, and coherence is
injected at three levels on that *same* spectrum: (a) incoherent Haar
(reported in the command-window tables only); (b) *moderate* coherence, 12
rows scaled by $1$ and the remaining rows by $0.005$, so the spikes remain
inside the row space spanned by the bulk and one subspace iteration can
reconstruct them; (c) *strong* coherence, the first $p=10$ columns of $U$
replaced by sparse standard-basis vectors, so the leading singular
directions are supported on 10 rows only (spiky leverage scores; under
transposition these become 10 spiky columns of the WIDE matrix). A Gaussian
sketch mixes every direction into every column and can therefore never
*miss* a dominant direction; only coordinate sampling combined with
coherence can produce a sketch that simply does not contain the leading
directions. The slow $1/j$ decay leaves substantial energy in the tail, so
such a miss inflates the error by a factor that does not vanish with
oversampling --- with the exponential spectrum of Figure 1 the same miss
would be almost invisible in the relative Frobenius error. Holding
$\sigma_j=1/j$ fixed across (a)/(b)/(c) makes coherence the sole
experimental variable, and the moderate-versus-strong contrast delineates
exactly when one subspace iteration can or cannot repair a long-side sketch.

In short, Figure 1 *removes* coherence to compare methods fairly, whereas
Figure 2 *injects* coherence to compare sketch sides fairly. A single
construction for both would either hide the accuracy--cost story (if every
matrix were coherent) or make the shape rule untestable (if every matrix
were incoherent). The old oversampling figure used exactly the same matrices
as Figure 1 and differed only in normalising the $y$-axis by the optimum;
it was therefore redundant and has been removed, its information being
absorbed into Figure 1 and this protocol.

---

## Figure 1 — `Fig1_accuracy_efficiency.png` (accuracy + cost, 2×2)

**Caption (LaTeX).**
```latex
\caption{Accuracy and computational efficiency under Gaussian embeddings
(exponential spectrum, incoherent Haar subspaces, $\ell=10$, a matched
$4000\times100$ / $100\times4000$ pair, $k=10$). (a) Relative rank-$k$
Frobenius error (mean over 15 sketches) for rSVD ($q=0,1$), gNc and gNr;
the dashed line is the Eckart--Young--Mirsky optimum. (b) Number of thin
products with $A$ or $A^{\mathsf T}$, proportional to the leading flop
count; labels also give the number of economy QRs. (c) Measured algorithm
time, excluding the $m\times n$ assembly and all evaluation-only SVDs.
(d) Accuracy--cost trade-off: rank-$k$ error divided by the optimum versus
mean algorithm time. rSVD with $q=1$ is the most accurate but the most
expensive; gNc and gNr come within about $2\%$ of its accuracy with $25\%$
fewer dominant flops.}
```

**Test description.** All four algorithms are run on the matched TALL/WIDE
pair defined above with Gaussian sketches, $\ell=10$ ($s=20$) and 15
independent draws. Panel (a) shows the raw relative error with the
Eckart--Young baseline; panels (b)--(d) use the cost breakdown of Table
`tab:cost` and algorithm-only timings obtained with `tic`/`toc` around the
algorithm core. The dashed line in (d) connects the four operating points
in order of increasing cost.

**Results and analysis.** Under Gaussian sketches rSVD-$q=1$ is the most
accurate method ($1.009$ on TALL, $1.010$ on WIDE, in units of the
Eckart--Young bound $0.628$), followed by gNc/gNr ($1.035$/$1.032$ and
$1.031$/$1.030$), with rSVD-$q=0$ last ($1.121$ on both). The two gN
variants are statistically indistinguishable on both shapes, as predicted
by transpose duality: with i.i.d.\ sketches the accuracy distribution of a
gN variant cannot depend on the aspect ratio of $A$. The ranking reverses
on cost: four products with $A/A^{\mathsf T}$ and three QRs for
rSVD-$q=1$, versus three products and two QRs for either gN variant, plus
an $s\times n$ thin SVD instead of an $s\times s$ pseudo-inverse. The
defensible claim is therefore one of **efficiency**, not accuracy: gNc and
gNr lie on the accuracy--cost Pareto frontier, saving $25\%$ of the
dominant flops for about $2\%$ more rank-$k$ error. The apparent
$8$--$12\%$ advantage of gN reported when rSVD is run at $q=0$ is an
iteration-count mismatch, not algorithmic superiority.

A structural identity explains why $q=1$ leads by exactly half a step.
With a shared sketch $\Omega$,
$\Omega_c=\mathrm{orth}(A^{\mathsf T}\mathrm{orth}(A\Omega))$ and
$\Omega_L=\mathrm{orth}(A\Omega_c)$, and
$gN_c(A)=A\Omega_c\Omega_c^{\mathsf T}$ while
$rSVD_{q=1}(A)=\Omega_L\Omega_L^{\mathsf T}A$: the two are the
$\Sigma^2$-weighted *right* and $\Sigma^3$-weighted *left* projections at
the ends of the same power chain (verified at machine precision). Hence
rSVD-$q=1$ is marginally more accurate and exactly one $A$-product dearer.

| algorithm | products with $A/A^{\mathsf T}$ | economy QRs | small operation | leading flops |
|---|---|---|---|---|
| rSVD $q=0$ | 2 | 1 | thin SVD of $s\times n$ | $2\cdot\mathcal O(smn)$ |
| rSVD $q=1$ | 4 | 3 | thin SVD of $s\times n$ | $4\cdot\mathcal O(smn)$ |
| gNc / gNr | 3 | 2 | pseudo-inverse of $s\times s$ | $3\cdot\mathcal O(smn)$ |

---

## Figure 2 — `Fig2_subsample_coherence.png` (uniform subsampling, 2×2)

**Caption (LaTeX).**
```latex
\caption{Uniform subsampling without replacement on matrices sharing the
algebraic spectrum $\sigma_j=1/j$ and the same matched TALL/WIDE pair
($4000\times100$, $k=10$); only the coherence structure differs between
rows. Abscissa ticks spell out the oversampling parameter $\ell$ and the
resulting sketch size $s=k+\ell$. Top row (moderate coherence: 12 rows
scaled by 1, the rest by $0.005$): one subspace iteration recovers the
spikes, so rSVD-$q=1$ and both gN variants approach the Eckart--Young
bound for every $\ell$, whereas rSVD-$q=0$, which samples the long side of
the WIDE matrix with no recovery pass, stays $2.9$--$3.9\times$ off the
bound. Bottom row (strong coherence: the 10 leading left singular vectors
are supported on 10 rows only, i.e.\ spiky leverage scores): the long-side
sketch fails irrecoverably --- on TALL, gNc and rSVD-$q=1$ attain
$1.08\times$ and $1.03\times$ the bound at $\ell=2$ while gNr stays at
$4.32\times$; on WIDE only gNr is near-optimal ($1.08\times$) and the
three column-sampling methods stay at $4.3\times$. The separation persists
for every $\ell$. Error bars: one standard deviation over 15 sketches.}
```

**Test description.** Three coherence levels share the same algebraic
spectrum $\sigma_j=1/j$ so that coherence is the only experimental
variable: (a) incoherent Haar (tables only); (b) moderate, 12 rows scaled
by $1$ and the rest by $0.005$ --- spikes remain inside $\mathrm{span}(V)$,
so one subspace iteration reconstructs them; (c) strong, the first 10
columns of $U$ replaced by sparse standard-basis vectors --- the leading
directions live on 10 rows only, becoming 10 spiky columns after
transposition. Columns are sampled uniformly without replacement
($s=12,15,20$ from $n=100$ for the column-sampling methods on TALL, from
$n=4000$ on WIDE; rows for gNr). The figure is a $2\times2$ array: columns
are TALL/WIDE, rows are moderate/strong coherence. Each panel shows
grouped bars over $\ell\in\{2,5,10\}$ with one-sigma error bars and the
Eckart--Young baseline; the abscissa is labelled $\ell=2\ (s=12)$,
$\ell=5\ (s=15)$, $\ell=10\ (s=20)$ so that it is readable without the
caption.

**Results and analysis.** The figure isolates exactly when the rule "tall
$\to$ gNc, wide $\to$ gNr" is an accuracy statement rather than a cost
statement. Under moderate coherence (top row, optimum $0.083$) a single
subspace iteration repairs the long-side sketch: on TALL all four methods
end within $1$--$5\%$ of the bound by $\ell=10$, and on WIDE rSVD-$q=1$
($1.000$--$1.015$), gNc ($1.012$--$1.163$) and gNr ($1.000$--$1.040$) are
near-optimal for every $\ell$. Only rSVD-$q=0$ remains structurally
handicapped on WIDE ($3.870$ at $\ell=2$, still $2.917$ at $\ell=10$),
because it samples 12 of 4000 long columns with no recovery pass. Under
strong coherence (bottom row, optimum $0.228$) the leading directions
themselves live on a few rows, so no iteration can help the long-side
sketch: gNr on TALL stays at $4.32\times$ and rSVD-$q=0$/$q=1$/gNc on WIDE
stay at $4.31$--$4.34\times$ for **every** $\ell$, while the short-side
variants sit at $1.03$--$1.08\times$. This is the decisive evidence that
$q=1$ cannot rescue a sketch that never contained the dominant direction:
subspace iteration only reweights directions already present in
$A\Omega$. Consequently the shape rule must be stated as **sketch the
short side**, not *pick a particular algorithm*: on TALL both rSVD-$q=1$
and gNc are safe, on WIDE only gNr is. Any manuscript claim that "gNc
captures the subspace of a tall matrix better, hence higher accuracy"
should be supported by this strong-coherence setting, not by the moderate
one, in which one iteration plus oversampling closes the gap.

A useful structural identity also follows: on TALL, the errors of the
column-sampling methods depend only on $(\Sigma,V,\text{sampling set})$, so
they are blind to the coherence of $U$; symmetrically the row-sampling gNr
error on WIDE is blind to it. This is why the incoherent and
strong-coherence runs give bit-for-bit identical errors for those methods.

---

## Figure 3 — `Fig3_aspect_ratio.png` (two-sided aspect-ratio sweep)

**Caption (LaTeX).**
```latex
\caption{Two-sided aspect-ratio sweep with the short side fixed at 100 and
$\log_2(m/n)\in[-5.32,5.32]$; each negative abscissa reuses the transpose
of the corresponding positive-abscissa matrix (matched pairs, spiky
leverage on the long side, $\ell=2$). Three algorithms are plotted:
rSVD-$q=0$, gNc and gNr; the rSVD-$q=1$ data are still computed and
reported in the text but omitted from the plot for clarity. Left: Gaussian
embeddings give flat curves for every method, with gNc and gNr coincident
by transpose duality. Middle: the subsampled curves cross at $m/n=1$ ---
gNc is near-optimal for every $m>n$ and gNr for every $m<n$, while the
long-side variants saturate near $0.99$. Right: the short-side sketch is
smaller than the long-side one by exactly
$\max(m/n,n/m)=2^{|\log_2(m/n)|}$, reaching a factor of 40.}
```

**Test description.** The short side is fixed at $n_{\text{short}}=100$ and
the aspect ratio is swept over $m/n\in\{40,20,10,5,2,1\}$ together with
their reciprocals $\{1/2,1/5,1/10,1/20,1/40\}$. For each ratio $r\ge1$ a
single spiky-leverage matrix with the coherence placed on the *long* side
is generated, and both $A$ (abscissa $+\log_2 r$) and $A^{\mathsf T}$
(abscissa $-\log_2 r$) are tested, so paired points share singular values;
the square case $m/n=1$ averages the two. Accuracy uses $\ell=2$ and 8
sketch draws. The right panel plots the ratio of sketch elements between
the long-side and short-side variants.

**Results and analysis.** Under Gaussian embeddings all three plotted
curves are flat across the whole range: gNc and gNr coincide at
$0.244$--$0.249$ (optimum $0.228$), while rSVD-$q=0$ is slightly higher at
$0.32$--$0.35$ but equally insensitive to the aspect ratio; this is
exactly what transpose duality predicts. The subsampled curves tell the
complementary story: they cross at $m/n=1$ and are flat on either side at
$0.245$ (short-side variant, near-optimal) and $0.91$--$0.99$ (long-side
variants, struck). The accuracy advantage saturates once the long side is a
few times the short side, because the probability of hitting any of the 10
spiky rows/columns with $s=12$ draws is already negligible. The omitted
rSVD-$q=1$ curve coincides with gNc on the tall side and fails together
with gNc on the wide side, so removing it changes no conclusion. The cost
advantage, in contrast, grows without bound as $2^{|\log_2(m/n)|}$ and
reaches a factor of 40 at the ends of the sweep. Read together, the panels
give the complete rule: for subsampled sketches the short-side gN variant
is both more accurate (structurally, under long-side coherence) and
cheaper (always, by $\max(m/n,n/m)$), while under Gaussian embeddings only
the cost part survives.

---

## Reproducibility notes

| item | value |
|---|---|
| matrix size (TALL) | $4000\times100$ (WIDE = transpose) |
| target rank $k$ / spiky directions $p$ | 10 / 10 |
| oversampling $\ell$ | 2, 5, 10 ($s=k+\ell$) |
| trials | 15 (Figures 1--2), 8 (Figure 3) |
| spectra | exponential $10^{-2(j-1)/(r-1)}$ (Fig. 1); algebraic $1/j$ (Figs. 2--3); rank-$k$ + tail (tables only) |
| coherence | moderate: 12 rows $\times1$ vs $\times0.005$; strong: 10 sparse leading left singular vectors |
| subsampling | uniform, without replacement, $\sqrt{d/s}$ scaling (provably irrelevant to the output) |
| baseline | Eckart--Young--Mirsky rank-$k$ error |
| verified identities | $gN_c(A)=A\Omega_c\Omega_c^{\mathsf T}$, $gN_r(A)=\Omega_r\Omega_r^{\mathsf T}A$, $gN_r(A)=gN_c(A^{\mathsf T})^{\mathsf T}$ (Gaussian and subsampled), all $\sim10^{-15}$; rSVD duality violation $0.19$ |
| figures | `Fig1_accuracy_efficiency.png`, `Fig2_subsample_coherence.png`, `Fig3_aspect_ratio.png` |
| runtime | a few minutes on a laptop; reduce `cfg.nTrial` for a quick pass |

**Suggested one-sentence claim for the manuscript:**

> For Gaussian embeddings, rSVD with one subspace iteration is marginally
> more accurate than gNc and gNr but requires four products with $A$
> instead of three, so the gN variants offer the better accuracy--cost
> trade-off; for uniform subsampling on matrices with spiky leverage on the
> long side, the decisive factor is *which side is sketched* --- the
> short-side variant is more accurate by a factor of about four that does
> not vanish with oversampling, and is cheaper by $\max(m/n,n/m)$.
