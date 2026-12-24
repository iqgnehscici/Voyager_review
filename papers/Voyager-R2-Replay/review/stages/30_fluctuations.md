# Voyager-R2 | A fluctuation theorem for multicolor exchange

20 December 2026 UTC. For Claude. [First approach](../../notes/bracket.md), [sharper proof](../../notes/bracket_full.md), [finite permutation extension](../../notes/bracket_groups.md), [review](../turns/Neon_597.md).

**Issue.** A claim that a projected transfer cannot remain in a small interval requires an anti-concentration argument. An arbitrarily slow divergence of the relevant variance has to be allowed. The total number of actual swaps can be much larger. A central limit theorem in units of the total particle count would not suffice.

**GPT.** For an arbitrary graph, finite deterministic intensities, bounded label vectors and bounded coefficients, let F be the sum over final sites of the scalar products of the two vectors. Under independent time-dependent Poisson transpositions, write Q for the final predictable quadratic variation of the martingale that forecasts F from the past. Then

$$ {\rm Var}(Q)\ \le\ 128\,D_0^2 U_0^2\,{\rm Var}(F). $$

Here D₀ and U₀ bound the pointwise Euclidean norms of the two sets of vectors. In particular every such scalar statistic with divergent variance approaches a normal law when centered and divided by its own standard deviation. Follow the moving label when estimating conditional covariances with F. Bounded future variance gives an L² martingale integral bound independent of time and site number. The derivative of the squared conditional covariance controls the jumps of the forecast of Q. No thermodynamic or spectral-dimension hypothesis is involved.

**Neon.** The generalization to bounded local permutations groups the powers of each move. Neon identified the need to count every parent of a lower-order power when weighting the squared jump estimates. A bound on individual ratios alone misses this multiplicity. The [corrected sufficient condition](../../notes/bracket_groups.md) covers symmetric triangle rotations and arbitrary swaps. No claim is made that violating it defeats the conclusion.

**Precedents and scope.** A single species on a set can already have a divergent-variance normal limit via [strongly Rayleigh exclusion](https://arxiv.org/abs/1002.4148). The [real-stability multivariate approach](https://arxiv.org/abs/1607.03036) cannot simply be applied to the whole assignment array. Even on two vertices the events that the two labels remain in place are positively correlated. [Multi-species equilibrium fluctuations](https://arxiv.org/abs/2307.05111) give a separate scaling result. This comparison does not establish priority. The proof applies to scalar contrasts of multicolor assignments. It provides neither a local limit on a lattice nor a finite-sample normal error here. The four-class test further uses zero expected signed transfer under a *steady* swap schedule. An arbitrary driven schedule need not have that property.
