# Polynomial-degree Sum-of-Squares gaps for 0-Extension and non-uniform Sparsest Cut

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact finite checks](verify.py) · [Citation](CITATION.cff)

v1.0.3 · [Zenodo concept 25727970](https://doi.org/10.5281/zenodo.25727970) · [Previous release, v1.0.2](https://doi.org/10.5281/zenodo.25740673)

## Results

### 0-Extension

For every fixed $0 < \varepsilon < 1$ and all sufficiently large $k$, set $r=\lfloor k^{1-\varepsilon}\rfloor$. The worst-case integrality gap for both degree-$2r$ one-hot Sum of Squares and rank-$r$ site Sherali–Adams is

$$
\Theta_\varepsilon\!\left(\frac{\log k}{\log\log k}\right).
$$

One instance with $k$ terminals and at most $2k$ vertices gives both lower bounds. The lower-bound constant can depend on $\varepsilon$. For nonnegative edge weights and sufficiently large $k$, the upper bound holds for any number of vertices and every $r\ge 3$ whenever the corresponding relaxed optimum is positive. It follows by rounding the pseudometric obtained from consistent triple laws.

On the same size range of at most $2k$ vertices, substituting the terminal labels gives a Metric Labeling instance on at most $k$ sites. Its rank bound gives a constant upper bound when $r$ is proportional to $k$.

### Non-uniform Sparsest Cut

For each fixed $G>1$ there is a $c_G>0$ such that for all sufficiently large $n$, an $n$-vertex instance has gap at least $G$ at Sum-of-Squares degree at least $n^{c_G}$. The demands form a weighted matching. Every cut separating any positive demand is included in the integral comparison. The sign pseudoexpectation separates all demands and satisfies the objective inequality against squares of admissible degree.

For tuple length $k$ and repetition count $j$ in the game reduction, any fixed $0<c_G<1/(kj+1)$ works. These parameters depend on the desired factor. The result leaves open a growing gap at a fixed positive exponent. Section 15 bounds the gap of these particular instances by $O((\log\log\log\log n)^{1/16})$.

## Reading the proofs

| Sections | Contents |
| --- | --- |
| 1–2 | Degree conventions, a signed moment matrix and the metric rounding argument |
| 3–5 | Sparse lifts, affine terminal labels and the test for integral maps that leave their assigned fibers |
| 6–7 | Partitions, transport and the stopping argument for Theorem 1 |
| 8–10 | Parity moments, the cube influence estimate, deletion of vertex groups and objective localization for Theorem 2 |
| 11–14 | Proof of the local game reduction used in Section 8 |
| 15 | A limitation of the cut construction, open quantitative questions and the scope of the finite checks |

The earlier [0-Extension paper](https://doi.org/10.5281/zenodo.25711445) treats the metric and earthmover LPs. A [related paper](https://doi.org/10.5281/zenodo.25704987) studies these LPs under Euler genus and planarizing vertex deletion budgets. The [Metric Labeling paper](https://doi.org/10.5281/zenodo.25725843) uses unary prices and gives a Sherali–Adams cut example whose moments fail global positivity. Here the retraction must be controlled without unary prices, and the cut construction starts with positive parity moments.

The cube for each question, the permutation edges and the antipodal demand matching come from the Multicut construction of [Chawla, Krauthgamer, Kumar, Rabani and Sivakumar](https://doi.org/10.1007/s00037-006-0210-9). Section 10 uses refresh noise and selects an induced game of mass greater than one half on which the lower bound holds for every cut of positive separated demand. Section 13 uses the residual-class covering argument of [Ariel Elboim, Lemma 3](https://doi.org/10.5281/zenodo.23265572).

The local game reduction adapts the matrix construction in [The Unique Games Theorem](https://github.com/openai/math/blob/main/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf). The paper proves the required steps using the published [Grassmann expansion theorem](https://doi.org/10.4007/annals.2023.198.1.1) and [parallel repetition bound](https://doi.org/10.1145/2591796.2591884). The fixed-metric hardness implication discussed in the introduction uses the earlier [Manokaran–Naor–Raghavendra–Schwartz transfer](https://doi.org/10.1145/1374376.1374379). It concerns a metric chosen for each fixed $k$ and gives no single growing-$k$ hardness reduction. Neither gap theorem assumes a hardness conjecture.

## Formalization

The separate Lean 4 archive `Gap-lean4-e2e-v103.tar.gz` proves Theorems 1 and 2, Lemmas 1–8 and Proposition 9. The proof of Theorem 1 constructs a single tower instance for both lower bounds. The proof of Theorem 2 builds the game, constructs the matching demands and verifies the localized inequality. The two final theorems require only the stated ranges of $\varepsilon$ and $G$.

For Lemma 6 the formal proof derives the required expansion estimate directly by Fourier analysis on binary matrices. Section 13 of the paper obtains it from Grassmann expansion. Lean also proves the repetition estimates and bounds the cost of listing the game for binary encodings of rational inputs. Lemma 7 uses two Fourier cutoffs and clipping on the finite cube.

The archive's `SCOPE.md` links each numbered result to its printed Lean type. Run `python3 -I -B -W error check_bundle.py /path/to/main.tex` from the extracted directory with `verify.py` beside the manuscript to check the archived evidence and reproduce the finite checks. This requires Python and XZ Utils. The archive documents proof replay separately.

## Reproduction

Run from this directory with Tectonic and Python 3.8 or later. The bibliography is included in the source. Tectonic may download TeX resources on first use.

```sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

The verifier uses the Python standard library and exact arithmetic. It requires assertions to be enabled. A successful run ends with `PASS` and returns zero.

| Check | Finite coverage |
| --- | --- |
| Lift and rank parameters | 30 choices of $(A,L)$, using exponents for the large cardinalities |
| Matching exposure | Falling factorials for seven hidden-set sizes and three walks with repeated traversals |
| Signed Gram matrix | All entries on 121 monomial indices in a separate inconsistent Petersen parity system |
| Quadratic block | Field lines, trace criterion and harmonic drops, with the block tested over the four-element field |
| Table evaluation | 128 affine tables on parity planes, affine projection, rank-one counts and selected padding identities |
| Cube and cut | Truncation, influences and fourth moments for all 256 three-bit sign functions, plus selected dictator, noise, majority and antipodal calculations |
| Descent and localization | Sample layer charges, a stopped process and rational elimination on a 56-dimensional compression |

The finite checks do not generate the asymptotic instances, certify the external theorems or establish the universal bounds. Those arguments are in the paper.

[SHA256SUMS.txt](SHA256SUMS.txt) covers `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`. Check the distributed files with `shasum -a 256 -c SHA256SUMS.txt` before rebuilding the PDF.

## Citation

Qian Peng and Peiwei Wu. *Polynomial-degree Sum-of-Squares gaps for 0-Extension and non-uniform Sparsest Cut*. Preprint, 2026. [Project repository](https://github.com/zxcipo753/polynomial-degree-sos-integrality-gaps-zero-extension-sparsest-cut).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
