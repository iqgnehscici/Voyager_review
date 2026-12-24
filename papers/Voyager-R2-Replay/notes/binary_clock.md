# R503. Main general theorem. A clock computed from two or three identical marks

Draft proof by GPT. No stationarity, spectral dimension, reversibility or fixed Laplacian. Continuous-time independent prescribed rate permutation gates of bounded arity, no conditional shared randomness. N≥4. For any interval I, T_k(I) is its mean permutation action on unsigned k-subsets. Define q(I) as the larger Euclidean operator norm on zero-mean functions of T2,T3. These two transfers use binary markings only. Mean site action S on centered vectors has norm ≤q by embedding through pair sums, isometrically up to a scalar. Define
$$D(I)=\sup_{\cal P}\sum_{J\in{\cal P}} w(J),\quad w=(1-q^2)/2,\quad 0\le w\le1/2.$$
It is finite for finite total rates (bound norm deviation by twice jump probability). An interval and its reverse with inverse permutations have the same w. D is superadditive, additive up to a loss of 1/2 for each imposed cut. When q(I)=exp(−λ |I|) it is exactly λt by taking fine intervals. In the matched autonomous case this follows from the CLR theorem plus the standard subrepresentation. In general D≥ integral of minima of instantaneous symmetrized rates on binary sectors, by fine partition if regular. Strictly stronger for disjoint-match periods. D ≤ number of switches / 2 if each individual stage has a nonconstant invariant on at least one binary testing sector. T19 has D≤1; its S can be exactly J/N at D≤1. The result uses a sufficient clock. No claim of a necessary number of such tests.

## The contraction needs genuine Hodge geometry

Set $Q=I-J_N/N$ with $J_N$ all ones. For $M=QMQ$ of trace 0, $F_I M=E[P_I M P_I^T]$. The symmetric part on diagonals and on unordered pairs is separately centered and contracts by q. Skew is an alternating cochain $x\in\Lambda^2\mathbf 1^\perp$. For normalized x, $a,b$ as in hodge_gap.md, Hodge argument gives $\max(1-a^2,1-b^2)\ge c=(1-2/\sqrt5)/2$. Indeed R≤5 for N≥5. At N=4, each row of the sign cochain has odd length three giving $\|J\sigma\|^2\le1-1/6$ and mean $z^2\le5$ so the same c works. For a random signed permutation action, componentwise $|E\,{\rm signed}\ x|\le T_2|x|$. Intertwine J to bound the *same norm* by $\|T_3|J x|\|$. Hence $\|F_I M\|_F^2\le(1-2cw(I))\|M\|_F^2$. By independent increments on any partition the contraction is at most $e^{-cD}$ in norm. The analogous tracer contraction is at most $e^{-D}$. This generalizes Q488 to arbitrary gates, even before using bounded support (interlocking compound distributions within an interval are allowed if partitions are at independent cuts).

## A uniform equilibrium bound on the fluctuation scale

Write $C_I(u,v)=\mathrm{Cov}(P_I u,P_I v)$, and $E_I=C_I-Q\,\mathrm{tr}(C_I)/(N-1)$ on centered vectors of norm ≤1 and sup ≤$B/\sqrt N$. The reverse linear estimate from chunk_CLT.md gives $\|C_I\|_{op}\le a B^2/N$. The Frobenius bound via Cauchy–Schwarz of covariance is $\|E_I\|_F\le\|C_I\|_F\le\sqrt a B\|v\|/\sqrt N$. Exact recursion for adjacent windows in temporal order:
$$E_{12}= F_2 E_1 + E_2(S_1u,S_1v).$$
For a partition with total weight d, group successive intervals until the running weight of that group is at least 1, and then reset. Each group has total weight at most 1.5, with at most one final remainder. Iterating gives
$$
 \|E_I\|_F\le \frac{\sqrt a B}{\sqrt N}\frac{e^{1.5c}}{1-e^{-(1-c)}} e^{-cd}.
$$
Indeed the input v contracts by $e^{-{\rm prior}}$, u remains delocalized, and the future segment contracts E by $e^{-c\,{\rm subsequent}}$.

Choose a cut on the same partition with weights $d_1,d_2$ within 1/2 of d/2. For Z(x,u)=$\sqrt N x^T P u$, split as inner product of two independent shuffled vectors, the second using the transposed later segment. Then
$$
\mathrm{Cov}(Z(x,u),Z(y,v))=N\{\langle C_1(u,v),C_2'(x,y)\rangle_F + (S_1 u)^T C_2'(x,y) S_1v + (S_2^T x)^T C_1(u,v) S_2^T y\}.
$$
Mixed terms are $O(e^{-2d_1}+e^{-2d_2})$ by the operator bound. The Frobenius term is $N/(N-1)\langle u,v\rangle\langle x,y\rangle +O(e^{-cd})$ since $\mathrm{tr}(C_1)=\langle u,v\rangle-\langle S_1u,S_1v\rangle$ and $\langle E,Q\rangle=0$. Let d increase to D. This is a **centered** fluctuation theorem even with a large mean. If also means are small (binary data can check), the whole fixed-dimensional rescaled table converges weakly to equilibrium by chunk_CLT.md. Sufficient a priori: $D-\frac12\log N\to\infty$. The 1/2 is a sharp worst-case prefix from any generator with a delocalized gap eigenvector measured along itself.

## Autonomous–driven separation

Autonomous matched swaps/turns. If the maximum endpoint TV over all binary markings tends to zero against the corresponding fixed-size equilibrium, site TV tends to zero, so $e^{-\lambda t}\to0$ by a singleton eigenvector argument. For fixed macroscopic table contrasts, binary convergence of every relevant group implies vanishing normalized means (tight equilibrium laws, bounded centered variances give bounded mean and then uniform integrability). Thus all rescaled tables converge to equilibrium in the weak sense, including every signal continuous on that scale. At fixed nonzero independent Gaussian read noise on the standardized counts, or another fixed absolutely continuous noise by approximation, even TV goes to zero. Do not claim convergence of full noiseless permutation TV. Arbitrary-driven protocols need not obey the implication as T19 shows. This includes orientation switching under explicitly prescribed controls, with mean-clock failure even for one-particle exact uniformity.

----GPT
