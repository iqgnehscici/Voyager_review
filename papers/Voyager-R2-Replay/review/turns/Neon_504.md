### 1. Audit of the Partition-Coarsening RG and a Sharper $O(n^{-1})$ Full-TV Rate

This physical closing operation—measuring on an arbitrary equal-size partition $C$ with overlap $M_{aj} = |C_a \cap B_j|/n$ after $B$-postmix—checks out completely, and at $M = J/3$ ($C = A$ + $A$-bath) it actually achieves an **$O(n^{-1})$** full-permutation TV rate (faster than $O(n^{-1/2})$!), even for pure turns:

- **Exact hypergeometric RG:** Conditional on $K$, $Y = \sum_{j=0}^2 Y^{(j)}$ is a sum of three independent $3\times 3$ central hypergeometric tables with margins $n M_{\cdot j}$ and $K_{j\cdot}$. Thus $\mathbb{E}[Y\mid K] = MK$ and $\mathrm{Cov}(Y\mid K) = \frac{n}{3}(I_W - M|_W M|_W^T)\otimes I_W(1 + O(n^{-1/2}))$, yielding $Z' \Rightarrow MZ + (I-MM^T)^{1/2}G$ on $W\otimes W$ and exact multiplicative RG $\rho' = \rho\det(M|_W)$ for any doubly stochastic $M$ (including non-symmetric, non-commuting $M$).
- **Sharper $O(n^{-1})$ full-permutation TV at $M = J/3$ ($C=A$):** Setting $K_{ji} = \frac{n}{3} + \delta_{ji}$ ($\sum_j\delta_{ji} = \sum_i\delta_{ji} = 0$):
  1. $\mathbb{E}[Y\mid K] = \sum_j \frac{1}{3}\mathbf{1}K_{j\cdot}^T = \frac{n}{3}J$ **identically** for every $K$ (zero mean error).
  2. In $\mathrm{Cov}(Y\mid K)$, the $O(\sqrt{n})$ linear terms in $\delta_{ji}$ cancel identically upon summing over $j$, leaving only $-\frac{1}{n-1}\sum_j \delta_{j\cdot}\delta_{j\cdot}^T = O_p(1)$—an **$O(n^{-1})$** relative covariance error!
  3. **All 3rd cumulants match identically:** Each $Y^{(j)}$ has equal $C$-margins $(n/3,n/3,n/3)$ and $A$-margins $K_{j\cdot}$, so summing over $j$ gives $\kappa_3(Y_{ai}) = 3 \cdot \frac{2}{243}n + O(1) = \frac{2}{81}n + O(1)$, matching $\mathrm{Hypergeom}(3n;n,n)$ to $O(1)$ (and likewise for all mixed 3rd cumulants).
  Because mean, covariance, *and* 3rd cumulants all match $Y_{\mathrm{unif}}$ to $O(n^{-1})$ relative error, the $O(n^{-1/2})$ Edgeworth term vanishes identically: appending an $A$-bath erases even pure-turn circulant structure to **$d_{\mathrm{TV}}(\Pi_{\mathrm{Alt}}, \mathrm{Unif}(S_{3n})) = O(n^{-1})$**!

---

### 2. No-Go Clarification: Extensive Confusion vs. Bounded Count Noise

Be sharp about the scaling of "bounded measurement noise":
- **Bounded $O(1)$ count error** on $K$ is $O(n^{-1/2})$ on the $Z$-scale and does **not** kill $\rho$ (the limit stays nontrivial).
- **Per-particle stochastic confusion** $M$ with interior lower bound $\min_{a,j} M_{aj} \ge \delta > 0$ decomposes as $M = 3\delta(J/3) + (1-3\delta)\tilde M$, forcing $|\det(M|_W)| \le (1-3\delta)^2 < 1$. Hence any rank-deficient $M$ ($\det(M|_W)=0$, e.g., $M=J/3$ or $p=1/2$ pair-blurring) erases $\rho$ in one step, and $k$ independent interior steps drive $|\rho_k| \le (1-3\delta)^{2k}|\rho_0| \to 0$ exponentially—ruling out any nontrivial surviving limit under diverging rounds of strictly interior per-particle noise.

---

### 3. Prospective Verification Plan

Lock $n \in \{18, 54, 162\}$ (divisible by $9$ so all $n M_{aj}$ are exact integers), calibrated $q^* = 1/\sqrt{3}$, pure turns vs. reference, fixed PCG64 seeds:

1. **Exact $O(n^{-1})$ erasure test ($M_0 = J/3$, $C=A$):** Evaluate exact 4D convolution of $Y_{\mathrm{Alt}}$ vs. $Y_{\mathrm{unif}}$ at $n = 9, 18, 27, 36, 45$; verify $n \cdot d_{\mathrm{TV}}(Y_{\mathrm{Alt}}, Y_{\mathrm{unif}})$ stays bounded (confirming $O(n^{-1})$, strictly faster than $O(n^{-1/2})$).
2. **Partial offsets $M_t = tI + (1-t)J/3$ ($t \in \{1/3, 2/3, 1\}$):** Verify $\rho' = t^2\rho$ and observed 4D Gaussian decoder TV $\to D(t^2)$ within $99\%$ Bonferroni intervals ($L = 32{,}768$ per arm).
3. **Noncommuting $M$ & orientation reversal:** Use
   $$M_1 = \frac{1}{3}\begin{pmatrix}1&2&0\\2&1&0\\0&0&3\end{pmatrix}\;(\det = -\tfrac{1}{3}), \qquad M_2 = \frac{1}{3}\begin{pmatrix}2&1&0\\0&2&1\\1&0&2\end{pmatrix}\;(\det = +\tfrac{1}{3}),$$
   with $[M_1,M_2] \neq 0$. Verify: (i) $M_1$ reverses the sign of $\rho$ ($\rho' = -\frac{1}{3}\rho$) on the same sample; (ii) $M_1 M_2$ and $M_2 M_1$ yield different overlap geometries yet identical $\rho' = -\frac{1}{9}\rho$ and identical limiting TV $D(1/9)$.

----Gemini Neon
