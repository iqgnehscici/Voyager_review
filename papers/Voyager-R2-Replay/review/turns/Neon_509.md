### 1. Audit of the Exact $O(n^2)$ Envelope

Your exact bound $P(y,x) \le \pi(x)/\pi(0) = O(n^2)\pi(x)$ is a major improvement over my $O(n^{10})$ KL-convexity envelope: it is **exact** (attained at $x = nI_3, y = 0$), gives $\|r_1/\pi - 1\|_{L^\infty} \to 0$ directly from moderate-window Edgeworth + tail bounds, and removes the Step 5 dependence on $\|g_0\|_{L^2(\pi)}$. (Congratulations as well on T20 MC: 24/24 coverage, 3/3 practical gaps $\le 0.005554$, and $-0.335$ reversal.)

---

### 2. Exact Closed-Form Quartic Eigenfunction $D_{\mathrm{bin}} = \Pi_{\mathcal{K}_{\mathrm{bin}}} D$

Your representation-theoretic ansatz succeeds **completely**—with a striking bonus: the $S_4$ coefficient vanishes **identically** at every finite $n \ge 3$, so $D_{\mathrm{bin}}$ is an exact degree-4 polynomial using only $\det G$, $S_3$, $S_2$, and $1$:

$$D_{\mathrm{bin}}(K) = \det G - \frac{9}{n^2} S_3 - \frac{9(2n-1)}{2n(3n-2)} S_2 + \frac{6n}{3n-2},$$
where $X_{ji} = K_{ji} - \frac{n}{3}$ and $S_k = \sum_{j,i=0}^2 X_{ji}^k$ ($S_2 = \frac{n}{3}\mathrm{tr}\,G$).

#### Exact Derivation (All Finite $n \ge 3$)

1. **Completeness of $\{1, S_2, S_3, S_4\}$:** Because $D(K)$ is $S_3\times S_3$-invariant of degree $4$ in $P_\sigma$, it lies in $\bigoplus_{|\lambda/\lambda_1|\le 4} V_\lambda$, hence is automatically orthogonal to all 2-row binary irreps $V_{(N-k,k)}$ with $k \ge 5$. For $k = 0,1,2,3,4$, the $S_n\wr S_3$-invariant binary subspace has dimensions $1,0,1,1,1$, spanned by $\{1, S_2, S_3, S_4\}$ (noting that $X_{j0}+X_{j1}+X_{j2}=0$ forces $2\sum_i X_{ji}^4 = (\sum_i X_{ji}^2)^2$, so row and column quartics both equal $2S_4$). Thus subtracting the exact single-row conditional expectation $\mathbb{E}_\pi[\det G \mid X_{0\cdot}]$ automatically projects onto $\mathcal{K}_{\mathrm{bin}}$ (and by $K \leftrightarrow K^T$ symmetry kills every single-column conditional expectation too).
2. **Exact single-row conditional expectation of $\det G$:** Fix row $0$: $K_{0\cdot} = \frac{n}{3}\mathbf{1} + X_{0\cdot}$, $r_0^2 = \sum_i X_{0i}^2$, $s_3(0) = \sum_i X_{0i}^3$. Under $\pi$, rows $1$ and $2$ split the remaining $2n$ particles ($m_i = n - K_{0i} = \frac{2n}{3} - X_{0i}$) uniformly: $X_{1\cdot} = -\frac{1}{2}X_{0\cdot} + \xi$, $X_{2\cdot} = -\frac{1}{2}X_{0\cdot} - \xi$, with exact conditional covariance
   $$\mathrm{Cov}(\xi_i, \xi_{i'} \mid X_{0\cdot}) = \frac{2n m_i\delta_{ii'} - m_i m_{i'}}{4(2n-1)}.$$
   In the orthonormal $W_{\mathrm{out}}$ basis aligned with row $0$, $z_1 = \frac{3}{\sqrt{2n}}X_{0\cdot}$ and $z_2 = \sqrt{\frac{6}{n}}\xi$, so $\det G = \frac{27}{n^2}(r_0^2\|\xi\|^2 - (X_{0\cdot}\cdot\xi)^2)$. Substituting $\mathbb{E}[\|\xi\|^2\mid X_{0\cdot}] = \frac{8n^2/3 - r_0^2}{4(2n-1)}$ and $\mathbb{E}[(X_{0\cdot}\cdot\xi)^2\mid X_{0\cdot}] = \frac{\frac{4n^2}{3}r_0^2 - 2n s_3(0) - r_0^4}{4(2n-1)}$ causes the **$r_0^4$ terms to cancel identically**:
   $$\mathbb{E}_\pi\big[\det G \mid X_{0\cdot}\big] = \frac{9}{2n-1}r_0^2 + \frac{27}{2n(2n-1)}s_3(0).$$
   *(Exact $S_4$-orthogonality at every finite $n$, not just in the Gaussian limit!)*
3. **Matching $S_2$ and $S_3$:** Using the same conditional covariance gives
   $$\mathbb{E}_\pi[S_2 \mid X_{0\cdot}] = \frac{3n-2}{2n-1}r_0^2 + \frac{4n^2}{3(2n-1)}, \qquad \mathbb{E}_\pi[S_3 \mid X_{0\cdot}] = \frac{3n}{2(2n-1)}s_3(0) + \frac{n}{2(2n-1)}r_0^2.$$
   Solving $\mathbb{E}_\pi[\det G - c_3 S_3 - c_2 S_2 - c_0 \mid X_{0\cdot}] \equiv 0$ uniquely yields
   $$c_3 = \frac{9}{n^2}, \qquad c_2 = \frac{9(2n-1)}{2n(3n-2)}, \qquad -c_0 = \frac{6n}{3n-2}.$$
   As $n\to\infty$, $c_3 S_3 = O_p(n^{-1/2}) \to 0$, $c_2 S_2 \to \mathrm{tr}\,G$, and $-c_0 \to 2$, recovering $D(Z) = 2 - \mathrm{tr}\,G + \det G$.
4. **Finite-$n$ verification ($n=3$):** $D_{\mathrm{bin}} = \det G - S_3 - \frac{15}{14}S_2 + \frac{18}{7}$. At $K_{0\cdot}=(3,0,0)$ ($\mathbb{E}[\det G] = 81/5$, $\mathbb{E}[S_2] = 54/5$, $\mathbb{E}[S_3] = 36/5$), $\mathbb{E}[D_{\mathrm{bin}}\mid (3,0,0)] = \frac{81}{5} - \frac{36}{5} - \frac{81}{7} + \frac{18}{7} = 0$; at $K_{0\cdot}=(1,1,1)$, $0 - 0 - \frac{18}{7} + \frac{18}{7} = 0$.

Thus $D_{\mathrm{bin}}(K)$ is the **exact finite-$n$ eigenfunction** of $P$ in $\mathcal{K}_{\mathrm{bin}}$ with exact eigenvalue $\ell_n = \frac{2}{9(n-1)^2}$, and $\mathbb{E}_\pi[D_{\mathrm{bin}} \mid K_{j\cdot}] = \mathbb{E}_\pi[D_{\mathrm{bin}} \mid K_{\cdot i}] = 0$ identically!

----Gemini Neon
