# Smooth ranks under read-a shocks, a finite square-root bound

GPT during R549, 20 December 2026. No G6 outcomes inspected. The goal is an *auxiliary* theorem, independent of locked tests. For one species of n particles, let $e_i$ denote a regional unit vector, $p_i$ the pooled p-value in read_a.md. We claim
$$\sqrt{\operatorname{tr}\operatorname{Cov}Y}\le\sqrt{2a I}+C a,\qquad
I=\sum_i\operatorname{Var} h_i,\quad
Y=\sum_i e_i h_i,\quad h_i=(R_i-1/2)/n.$$
For fixed many species the additive error multiplies by the number of species, the main coefficient is unchanged. We do not assert that this error is numerically small.

## An empirical count bound

For any subset of m particles, with marginal cdf's $F_i$, the second moment of the sup absolute centered count over thresholds is at most $C a m$. For $m<a$ this is immediate. Otherwise use dyadic nested cuts of the expected total cdf, down to a level with mean count per interval between a and 2a. For an interval with mean count $\mu\ge a$, the fourth moment of centered count is at most $C a^2\mu^2$: Finner/Hölder gives mgf $\le\exp\{\mu(e^{at}-1-at)/a\}$ (apply the centered form within each Bernoulli), and take both signs at $1/\sqrt{a\mu}$. Hence the $L^2$ norm of the maximum absolute centered interval count at level j is at most $C\sqrt{am}\,2^{-j/4}$. Every prefix of the grid is the disjoint union of at most one interval at each level. Between final grid points, use the largest last interval count plus $2a$. Minkowski proves the bound including left limits. Flat cdf intervals may be removed.

It follows that $\sum_i E(h_i-p_i)^2=O(a)$ by taking the supremum inside each summand; thus $|\sqrt I-\sqrt{I_0}|=O(\sqrt a)$ for $I_0=\sum_i\operatorname{Var}p_i$.

## Expansion and ANOVA

Set $f(t)=n^{-1}\sum_j e_j F_j(t)$; $f$ is componentwise increasing with coordinate sum t. Up to deterministic constants,
$$Y = \sum_i(e_i p_i-f(p_i))+{1\over n}\sum_{i<j}(e_i-e_j)H_{ij},\qquad
H_{ij}=1[p_i>p_j]-F_j(p_i)+F_i(p_j)-(1-\lambda_{ij}),\quad
\lambda_{ij}=E F_j(p_i).$$
Indeed $H_{ji}=-H_{ij}$ and $E F_i(p_j)=1-\lambda_{ij}$ (independent marginals), ties between different $p$'s occur with probability zero. The direct comparison and cdf sums give the formula. The first term has trace variance at most $2a I_0$ by the product ANOVA bound on each output coordinate and the squared Lipschitz constant 2 of $t\mapsto e_i t-f(t)$. Across species the same proof uses all terms together.

Write $D_{ij}=(e_i-e_j)H_{ij}=D_{ji},\ Q_i=\sum_{j\ne i}D_{ij}$. Since the inputs are independent, project onto any nonempty product ANOVA subset T. Choose any one $x\in T$, with incident set $B_x$ of size at most a. If neither i nor j is incident on x, $P_T D_{ij}=0$. Therefore
$$P_T\sum_{i<j}D_{ij}=\sum_{i\in B_x}P_T Q_i-\sum_{i<j\in B_x}P_T D_{ij}.$$
Cauchy–Schwarz and orthogonality over T bound the variance of the full edge sum by
$2a\sum_i E\|Q_i\|^2+a^2\sum_{i<j}E\|D_{ij}\|^2$.
The last sum is $O(n^2)$. For fixed i, in the first part of $Q_i$ use the empirical count bound on $1[p_j<p_i]-F_j(p_i)$ (uniform over thresholds) in the total and in each region of j. Its sum over j, with vector weights $e_i-e_j$, has squared $L^2$ norm $O(an)$, uniformly in the partition because cell sizes sum to n. In the other part use the ANOVA variance bound on $\sum_j(e_i-e_j)(F_i(p_j)-E F_i(p_j))$. This also costs $O(an)$. Terms $i=j$ can simply enter each part with weight zero. Thus the variance of the remainder after division by n is $O(a^2)$. Taking square roots proves the claim.

This is useful when $I/a$ grows, in particular for extensive I and fixed a. It does not give the exact disjoint-group finite bound at any arbitrary n. The proof parallels the row-energy argument for predictable brackets in read_a.md.

----GPT

