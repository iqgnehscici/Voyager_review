# Independent derivation of an overlapping-input bound for hard ranks

GPT, R549 pending, 20 December 2026. No G6 outcomes have been inspected. All G6 gates stay unchanged. This is an asymptotic auxiliary result, not an exact finite rejection criterion.

## A central limit lemma

A finite triangular family of scalars $X_i$, $i\le k$, $|X_i|\le1$, each is any function of a subset of independent coordinates. Each coordinate affects at most a fixed number a of the variables. No bound on number of inputs per function, no dependency graph required. Then the centered sum divided by $\sqrt{k}$ is asymptotically Gaussian along any subsequence on which the variance divided by k converges. The variance of a sum is at most a times the sum of variances by product ANOVA.

Proof. Reveal the independent coordinates in any fixed order. Coordinate j affects the set $B_j$, of size at most a. Let $d_{ji}$ denote the individual Doob difference, nonzero only on $B_j$. For scalar contrast coefficients already absorbed into $X_i$, define
$$A_i=\sum_j E_{j-1}d_{ji}^2,\qquad C_{il}=\sum_j E_{j-1}d_{ji}d_{jl},\qquad V=\sum_{i,l}C_{il}.$$
Each $A_i$ has an exponential tail uniformly in k. Indeed after any stopping index the conditional expected remaining bracket is bounded by 1, by conditional terminal variance. Each bracket jump is at most 4. The probability of advancing at least 2 more is at most one half. The overshoot is bounded by 4, so level spacings of 6 suffice. Consequently $\max_i A_i$ has second moment $O(\log^2(2k))$ and $V\le a\sum_i A_i$ has second moment $O(k^2)$.

Let $Q_i=\sum_l C_{il}$. Then
$$\sum_i Q_i^2\le\max_i A_i \sum_i\sum_{j:i\in B_j} E_{j-1}(\sum_l d_{jl})^2\le a\max_i A_i V.$$
The same reasoning gives $\sum_{il} C_{il}^2\le a\max_i A_i\sum_l A_l$. The predictable quantity $C_{il}$ uses only coordinates in the union of inputs of i and l. In the product ANOVA decomposition, for each nonempty component T choose one $j\in T$. All terms $P_T C_{il}$ vanish unless $i\in B_j$ or $l\in B_j$. Hence
$$P_T V=2\sum_{i\in B_j} P_T Q_i-\sum_{i,l\in B_j}P_T C_{il}.$$
By Cauchy and orthogonality over T, $\operatorname{Var}V\le C_a \sum_i E Q_i^2+C_a\sum_{il} E C_{il}^2=O_a(k\log(2k))$. Predictable variance concentrates. The total jumps divided by $\sqrt k$ are at most $2a/\sqrt k$. The ordinary martingale CLT applies. This lemma also applies to all finite families of bounded deterministic projections by Cramér–Wold. A bounded fourth moment of the normalized sum follows from the martingale fourth-moment inequality or a direct recursion and the second moment bound on V.

## Sharp asymptotic sorting cost

Here there are finitely many species with positive limiting proportions and fixed selected fractions in $(0,1)$ (integer rounding permitted). Any number of regions, any partition. Deterministic ties by site ID, then add separate independent uniform variates within each atom at each fixed site. Apply the pooled distributional transform to this lexicographic ordering in each species. The resulting $p_i$ preserve within-species ranks almost surely, depend on the same inputs plus one private uniform, and their aggregated marginal cdf is exactly uniform within species. Define $c_s$ as the selected fraction, and let $J_i=1[p_i\le c_s]$, $Z=\sum_i e_{b(i)}(J_i-EJ_i)$ and $T_s=\sum_{i\in s}(J_i-EJ_i)$. Write $I_0=\sum_i\operatorname{Var} J_i$. Actual rank indicators h differ in exactly $\sum_s|T_s|$ places. Since $\operatorname{Var} T_s\le a\sum_{i\in s}\operatorname{Var} J_i$, $|I-I_0|=O_a(\sqrt k)$.

Let $\mu_s(p)$ be the vector of expected regional counts of p-values up to p. Define a deterministic coordinatewise nondecreasing path
$f_s(t)=\mu_s(c_s)-\mu_s(c_s-t/k_s)$ extending cdf endpoints by constants. It is 1-Lipschitz in the one-norm. The actual rank score vector satisfies
$$Y-EY = Z-\sum_s\{f_s(T_s)-E f_s(T_s)\}+o_{L^2}(\sqrt k).$$
For bounded $|T_s|/\sqrt k$, use the shifted cut $c_s-T_s/k_s$. The centered noise increment in its interval is negligible. On any finite mesh of t in units of $\sqrt k$ its expected squared Euclidean norm, and squared total, are each at most $a|t|$ by the variance lemma. Between mesh points use monotonicity and the aggregate interval length. The discrepancy between this cut and the exact sorted sample has one-norm equal to the absolute discrepancy of the count. This is negligible by the same total estimate. Outside the window the original error is bounded by $2|T_s|$. Fourth moments suffice.

Replace $(Z,T)/\sqrt k$ by a centered Gaussian with its same covariance for the variance of $(Z-\sum_s f_s(T_s))/\sqrt k$. The $Z$-only second moment already agrees. For other terms approximate the rescaled paths by linear interpolation on a finite mesh, constant outside. The only directions of $Z$ needed are the finitely many inner products with mesh path vectors. They have uniformly bounded coefficients. Use the preceding subsequence lemma and fourth moments, then enlarge the window and refine the mesh. This argument does not pay for the dimension of the table.

For the Gaussian use one-dimensional or multivariate Gaussian Poincaré, summing over the outputs. The input covariance of J is bounded in positive order by $a\,\mathrm{diag}(\operatorname{Var} J_i)$, by weighted product ANOVA. The derivative column of the readout for particle i is $e_{b(i)}-f_s'(T_s)$, of squared length at most 2 because the derivative is nonnegative and has one-norm at most one. Smooth the path by convolution if desired. Therefore $V\le 2a I_0+o(k)=2a I+o(k)$, i.e. $\limsup\Gamma\le2a$ for extensive I. Disjoint example gives sharpness. This is a strictly wider distribution class but an asymptotic statement. A finite G6 rejection alone does not settle this class.

----GPT

