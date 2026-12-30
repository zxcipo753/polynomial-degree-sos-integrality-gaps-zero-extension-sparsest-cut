# Polynomial-degree Sum-of-Squares gaps for 0-Extension and non-uniform Sparsest Cut

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) | [Exact finite checks](verify.py) | [Citation](CITATION.cff) | [Zenodo concept](https://doi.org/10.5281/zenodo.25727970)

Release v1.1.3 · First released December 29, 2026.

## Results

**0-Extension.** Fix $0<\varepsilon<1$ and put $r=\lfloor k^{1-\varepsilon}\rfloor$. For all sufficiently large $k$, uniformly over terminal aspect ratio bounds $R\ge 1$, the worst-case gap for both degree-$2r$ one-hot Sum of Squares and rank-$r$ site Sherali-Adams is

$$
\Theta_\varepsilon\!\left(\min\left\{\sqrt R,\frac{\log k}{\log\log k}\right\}\right).
$$

The aspect ratio is the ratio of the largest to the smallest positive terminal distance. A single instance with $k$ terminals and at most $k^{1-\delta_\varepsilon}$ nonterminals witnesses both lower bounds for some $\delta_\varepsilon>0$. The upper bounds allow any number of vertices and every $r\ge2$. Minimizing transport cost between each pair of vertex marginals gives a feasible metric LP solution. The lower bound varies the width and degree of the last lift while keeping its diameter controlled by the target gap. With unrestricted aspect ratio the gap has order $\log k/\log\log k$.

**Non-uniform Sparsest Cut.** For each fixed $G>1$ and all sufficiently large $n$, an $n$-vertex instance has gap at least $G$ at Sum-of-Squares degree at least $n^{c_G}$ for some $c_G>0$. On $2N$ vertices, where $N=\lfloor n/2\rfloor$, the capacity graph is simple and cubic. The demands form an edge-disjoint perfect matching. Every edge has weight $1/N$, and an odd $n$ leaves one isolated vertex. For some $s>0$ depending only on $G$, every cut separating positive demand has ratio at least $4Gs$. The sign pseudoexpectation separates every demand and certifies $P\le sQ$ against squares of admissible degree. If the capacity graph has maximum degree at most two, the ordinary sign ratio relaxation is exact at degree four for arbitrary nonzero demands.

Any fixed $0<c_G<1/(kj)$ works for the tuple length $k$ and repetition count $j$ chosen for $G$. Proposition 9 bounds the gap of this construction by $O((\log\log\log\log n)^{1/16})$ even at degree two. The same argument gives $G=O((\log\log\log(1/c_G))^{1/16})$ for this choice of parameters. A growing gap at one fixed positive exponent remains open in general.

## How the proofs fit together

| Sections | Main step |
| --- | --- |
| 1 and 2 | Problem definitions, local assignment indicators, signed Gram blocks and rounding pair laws |
| 3 to 5 | Sparse lifts, affine terminal labels and the test for maps leaving their fibers |
| 6 and 7 | Partitions, transport, the first loss of spread, terminal counts and aspect ratio |
| 8 | Theorem 3 and the local game lemma, with an inconsistent parity system as input |
| 9 and 10 | Cube influences, transfer to weighted demands and the cubic construction for Theorem 2 |
| 11 to 13 | Quadratic noise, folded affine tables, decoding and repetition for Lemma 6 |
| 14 | A Fourier fourth-moment bound for matrix slices and a collision proof for projection games |
| 15 | The cut construction's quantitative ceiling, open questions and scope of the checks |

### The degree and objective bounds

A game key reads one bit at a singleton position and only the first two at a retained equation. Both ends of each component test use the same tuple of equations. Thus $2kj$ bits suffice per repeated label and one law on at most $3kj$ bits suffices per test. From parity order $r_\oplus=\lfloor\gamma v/8\rfloor$ on $v$ bits, Theorem 3 gives degree $2h$ with $h=\lfloor r_\oplus/(2kj)\rfloor$. Substitution preserves positivity by congruence.

Theorem 4 takes a game of sufficiently small value and pseudo-error at most $s/4$. On the induced game of original mass $W>1/2$, the dictator substitution gives the identities

$$
 Q=W,\qquad P=(sW+B_H)/2,
$$

where $B_H$ is the weight of violated surviving constraints before renormalization. For the game of Theorem 3, conditional on the sampled equations, every satisfying assignment has the same mean test error $\rho$. An indicator $F$ on at most $2h-2$ game vertices and a full test use at most $2kj(2h-2)+3kj\le 2r_\oplus$ parity bits. Their common law gives

$$
L(B_{\mathcal G} F)=\rho L(F).
$$

On deleting edges each discarded error is a sum of squares of linear forms, so the inequality for squares passes to the induced game. One copy gives the localized bound through degree $2h$ on $O_G(v^{kj})$ cut vertices. For general permutation games with only a mean error guarantee, Theorem 4 instead uses $\max(1,\lceil 24(r-1)/s\rceil)$ independent copies for each $1\le r\le h$. It averages the normalized violation cost and preserves degree $2r$.

### From weights to a cubic graph

In the weighted instance each vertex belongs to one demand pair, and its incident capacity is at most twice the demand weight. We replace it by a block with a small number of degree-two vertices for external edges. The internal cut pays for every changed external endpoint under majority rounding, with an additional charge for every changed vertex. This second charge controls even a single separated demand. Rounding edge multiplicities in the required parity class makes every capacity degree three. Assigning one sign throughout each block preserves the moment degree. The output threshold is the weighted threshold multiplied by an absolute constant.

### Sources and scope

The affine game construction follows [The Unique Games Theorem](https://github.com/openai/math/blob/main/preprints/The-Unique-Games-Theorem-September-23-2026/paper.pdf), with the residual-class argument of [Ariel Elboim, Lemma 3](https://doi.org/10.5281/zenodo.23265572). The paper proves the rules and estimates it needs, including the matrix consequence of [Grassmann expansion](https://doi.org/10.4007/annals.2023.198.1.1) and the [parallel repetition bound](https://doi.org/10.1145/2591796.2591884). The cube, permutation edges and antipodal demands follow [Chawla, Krauthgamer, Kumar, Rabani and Sivakumar](https://doi.org/10.1007/s00037-006-0210-9).

Earlier work treats the [metric and earthmover LPs](https://doi.org/10.5281/zenodo.25711445), [genus and planarizing deletion budgets](https://doi.org/10.5281/zenodo.25780531), and [Metric Labeling and a Sherali-Adams cut gap](https://doi.org/10.5281/zenodo.25737139). Section 15 cites the Metric Labeling rank bound for the separate comparison at larger ranks. The [fixed-metric hardness transfer](https://doi.org/10.1145/1374376.1374379) in the introduction is conditional and gives no single growing-$k$ reduction. Neither main gap theorem assumes a hardness conjecture.

## Verification scope

The companion archive `Gap-lean4-e2e-v113.tar.gz` contains the Lean 4 proofs of Theorems 1–4, Lemmas 1–8 and Proposition 9. The proof of Theorem 2 constructs the graphs used in Proposition 9 and also treats degree-four exactness for capacity graphs of maximum degree two.

In Section 2 the formal proof bounds pair costs using differences of mean distances to terminals. It proves the influence bound by a discrete argument and uses cycles and spokes to build cubic blocks. In Section 14 a weighted energy argument supplies the dense slice. The repetition estimate uses $(1-g^2/20)^j$, with the repetition count chosen for that bound. The fourth-moment estimate for general real functions and the denominator 16 in the paper are outside the formalization. The Python examples are independent of the proofs.

## Reproduction

Place the archive beside `main.tex` and `verify.py`. Run the following commands in that directory with Python 3.10 or later, assertions enabled and XZ Utils available. The archive expands into `Gap-lean4-e2e-v113/`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IB -W error verify.py
shasum -a 256 -c SHA256SUMS.txt
tar -xzf Gap-lean4-e2e-v113.tar.gz
cd Gap-lean4-e2e-v113
shasum -a 256 -c SHA256SUMS
python3 -IB -W error check_bundle.py --paper ../main.tex --paths
```

The archive check reads the saved transcripts and streams the exported proof graph. The archive README gives the environment for a fresh kernel replay.

The verifier uses integers and rational arithmetic from the standard library. Success ends in a `PASS` line with exit status zero. The program tests lift and aspect ratio parameters, hidden rows, affine rules, signed moment matrices, binary matrix decompositions, collision rounding, cube noise and the stopping argument. It also tests a small folded table with repeated equations and overlapping multipliers, a finite tensor compression, parity rounding, all cuts on a pair of small blocks and integer lengths on cycles. These examples do not prove the asymptotic bounds.

The bibliography is included in [main.tex](main.tex). [SHA256SUMS.txt](SHA256SUMS.txt) covers the manuscript source and PDF, verifier, README and CITATION.cff.

## Citation

Qian Peng and Peiwei Wu. *Polynomial-degree Sum-of-Squares gaps for 0-Extension and non-uniform Sparsest Cut*. Preprint, 2026. [Project repository](https://github.com/zxcipo753/polynomial-degree-sos-integrality-gaps-zero-extension-sparsest-cut).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
