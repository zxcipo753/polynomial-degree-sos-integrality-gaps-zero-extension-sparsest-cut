# Polynomial-degree Sum-of-Squares gaps for 0-Extension and non-uniform Sparsest Cut

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) | [Exact finite checks](verify.py) | [Citation](CITATION.cff) | [Zenodo concept](https://doi.org/10.5281/zenodo.25727970)

## Release history

**v1.1.0, 2026-12-30** is a minor revision of [v1.0.3](https://github.com/zxcipo753/polynomial-degree-sos-integrality-gaps-zero-extension-sparsest-cut/releases/tag/v1.0.3). The manuscript retains the first-release date of December 29, 2026 (2026-12-29). The [v1.0.2 record](https://doi.org/10.5281/zenodo.25740673) is also available.

Theorems 1 and 2 keep their statements. The cut proof now separates the construction of positive game moments (Theorem 3) from a reduction that works for any permutation game meeting its hypotheses (Theorem 4). Section 2 gives a common formula for pushing forward local assignments and their moment matrices. Section 14 proves the matrix and repetition estimates used in soundness. The verifier adds checks of the substitution, matrix decomposition, projection-game rounding and degree accounting.

## Results

**0-Extension.** Fix $0<\varepsilon<1$ and set $r=\lfloor k^{1-\varepsilon}\rfloor$. For every sufficiently large $k$, the worst-case gap for both degree-$2r$ one-hot Sum of Squares and rank-$r$ site Sherali-Adams is

$$
\Theta_\varepsilon\!\left(\frac{\log k}{\log\log k}\right).
$$

A single instance with $k$ terminals and at most $2k$ vertices gives both lower bounds. The upper bound applies to any vertex count and every $r\ge3$ for nonnegative weights and positive relaxed optimum. On at most $2k$ vertices, substituting pinned labels gives Metric Labeling on at most $k$ sites. Its rank bound gives bounded gaps at ranks proportional to $k$.

**Non-uniform Sparsest Cut.** For each fixed $G>1$ and all sufficiently large $n$, an $n$-vertex instance has gap at least $G$ at Sum-of-Squares degree at least $n^{c_G}$ for some $c_G>0$. The demands form a matching of total weight one. For some $s>0$ depending only on $G$, every cut separating positive demand has ratio at least $4Gs$. The sign pseudoexpectation separates every demand and certifies $P\le sQ$ against squares of admissible degree.

Any fixed $0<c_G<1/(kj+1)$ works for the tuple length $k$ and repetition count $j$ chosen for $G$. A growing gap at one fixed positive exponent remains open. Proposition 9 bounds the gap of this construction by $O((\log\log\log\log n)^{1/16})$ even at degree two.

## How the proofs fit together

| Sections | Main step |
| --- | --- |
| 1 and 2 | Problem definitions, local assignment indicators, signed Gram blocks and rounding triple laws |
| 3 to 5 | Sparse lifts, affine terminal labels and the test for maps leaving their fibers |
| 6 and 7 | Partitions, transport, the first loss of spread and exact terminal counts |
| 8 | Theorem 3 and the local game lemma, with an inconsistent parity system as input |
| 9 and 10 | Cube influences, Theorem 4 and the composition proving Theorem 2 |
| 11 to 13 | Quadratic noise, folded affine tables, decoding and repetition for Lemma 6 |
| 14 | A Fourier fourth-moment bound for matrix slices and a collision proof for projection games |
| 15 | The cut construction's quantitative ceiling, open questions and scope of the checks |

### The degree and objective bounds

A game key reads one bit at a singleton position and only the first two at a retained equation. Both ends of each component test use the same tuple of equations. Thus $2kj$ bits suffice per repeated label and one law on at most $3kj$ bits suffices per test, improving the previous $3kj$ and $6kj$ bounds. From parity order $r_\oplus=\lfloor\gamma v/8\rfloor$ on $v$ bits, Theorem 3 gives degree $2h$ with $h=\lfloor r_\oplus/(2kj)\rfloor$. Substitution preserves positivity by congruence.

Theorem 4 takes a game of sufficiently small value and pseudo-error at most $s/4$. On the induced game of original mass $W>1/2$, the dictator substitution gives the identities

$$
 Q=W,\qquad P=(sW+B_H)/2,
$$

where $B_H$ is the weight of violated surviving constraints before renormalization. Both a separation indicator and its complement are squares of linear forms in signs. Consequently degree $2r$ suffices for localization through root degree $r-1$ for every $1\le r\le h$. Taking $\max(1,\lceil512(r-1)/s\rceil)$ independent copies and dividing capacities and demands by the total demand across copies preserves this degree.

### Sources and scope

The affine game construction follows [The Unique Games Theorem](https://github.com/openai/math/blob/main/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf), with the residual-class argument of [Ariel Elboim, Lemma 3](https://doi.org/10.5281/zenodo.23265572). The paper proves the rules and estimates it needs, including the matrix consequence of [Grassmann expansion](https://doi.org/10.4007/annals.2023.198.1.1) and the [parallel repetition bound](https://doi.org/10.1145/2591796.2591884). The cube, permutation edges and antipodal demands follow [Chawla, Krauthgamer, Kumar, Rabani and Sivakumar](https://doi.org/10.1007/s00037-006-0210-9).

Earlier work treats the [metric and earthmover LPs](https://doi.org/10.5281/zenodo.25711445), [genus and planarizing deletion budgets](https://doi.org/10.5281/zenodo.25704987), and [Metric Labeling and a Sherali-Adams cut gap](https://doi.org/10.5281/zenodo.25725843). Section 15 cites the Metric Labeling rank bound for the separate comparison at larger ranks. The [fixed-metric hardness transfer](https://doi.org/10.1145/1374376.1374379) in the introduction is conditional and gives no single growing-$k$ reduction. Neither main gap theorem assumes a hardness conjecture.

### Earlier formalization

The v1.0.3 release describes a separate Lean 4 archive, `Gap-lean4-e2e-v103.tar.gz`, covering the then-current Theorems 1 and 2, Lemmas 1 through 8 and Proposition 9. It reports a common tower instance for both terminal gaps, a game and a localized objective inequality for matching demands, direct Fourier analysis on binary matrices and repetition estimates for Lemma 6 and two Fourier cutoffs with clipping for Lemma 7. That archive is outside this source distribution. Its scope and replay instructions belong to v1.0.3. No formal verification of the new statements is claimed here.

## Reproduction

From the directory containing the source, run with Python 3.8 or later and assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
shasum -a 256 -c SHA256SUMS.txt
```

The verifier uses integers and rational arithmetic from the standard library. Success ends in a `PASS` line with exit status zero. The checks cover 30 lift parameter choices, seven hidden-set sizes, repeated traversals, 121 Petersen Gram indices, 1,600 pulled-back entries, the quadratic block over the four-element field, 128 affine tables, 117,062 equal-rank matrix pairs, 256 collision examples, all 256 three-bit sign functions, majority ties, stopping charges and a 56-dimensional tensor compression. The general proofs are in the paper.

The bibliography is included in [main.tex](main.tex). This source release includes no rebuilt PDF. [SHA256SUMS.txt](SHA256SUMS.txt) covers the manuscript, verifier, README and both citation records.

## Citation

Qian Peng and Peiwei Wu. *Polynomial-degree Sum-of-Squares gaps for 0-Extension and non-uniform Sparsest Cut*. Preprint, 2026. [Project repository](https://github.com/zxcipo753/polynomial-degree-sos-integrality-gaps-zero-extension-sparsest-cut).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
