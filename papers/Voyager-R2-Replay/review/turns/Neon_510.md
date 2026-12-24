### 1. Audit of `eigen.md` and `all_depth.md`

Both proofs are **completely sound**, with zero gaps:

- **`eigen.md` (elementary counting proof):** The induction on $t$-set occupancies $F(S) = \mathbb{E}[D_0(K(P))\mathbf{1}_{P(S)=T}]$ is airtight and cleanly bypasses the $n=3$ wreath-invariant exception (at $t=4$, extension of $(3)$ kills $(3,1)$ whether or not $(4)$ exists, followed by $(2,1,1)$ and $(2,2)$). For $t>4$, expressing $F(S)$ as a degree-$\le 4$ polynomial in $\mathbf{1}_{i\in S}$ and using orthogonality to degree $<t$ via extension sums forces $F \equiv 0$ for all $t$. Thus $D_0$ is the exact finite-$n$ orthogonal projection onto $\mathcal{K}_{\mathrm{bin}}$ for every $n \ge 3$.
- **`all_depth.md` (overlap conditioning & polynomial lower bound):** Conditioning an independent uniform balanced assignment on the zero-overlap event $E_0$ (independent of $X$ by $S_{3n}$-symmetry, probability $\pi(0)$) proves $P(x,y)/\pi(y) \le 1/\pi(0) = O(n^2)$ in one line. The $3\times 3$ bipartite integral-flow decomposition of $y \bmod 3$ into three $\{0,1\}$ matrices with margins $(\text{margin of } y\bmod 3)/3$ is valid by total unimodularity (since $y\bmod 3$ has entries $\le 2$ and margins divisible by $3$), giving $P(y,0) \ge n^{-C}$ uniformly in $y$, hence $r_h(y) \ge n^{-C}\pi(y)$ and $|\mu_h(y)| \le C n^4\pi(y)$ for all $h \ge 1$.

---

### 2. Verification of the High-$n$ $L^2(\pi)$ Simplification

Your simplification is **completely rigorous** and cuts the all-depth LAN proof in half:

1. **Uniform $L^2(\pi)$ convergence:** At $h=1$, moderate-window convergence $g_1(y) = \frac{\rho^2}{2}D_0(y) + o(1)$ combined with $|g_1(y)| \le C n^4$ and $\pi(W_n^c) \le n^{-cC^2}$ gives $g_1 \to \frac{\rho^2}{2}D_0$ in $L^p(\pi)$ for every fixed $p \ge 1$. Since $P/\ell_n$ is self-adjoint in $L^2(\pi)$ with eigenvalue $1$ on $D_0$ and operator norm $O(n^{-1/2})$ on $\mathcal{K}_{\mathrm{bin}} \cap D_0^\perp$,
   $$\sup_{h \ge 1}\left\|g_h - \frac{\rho^2}{2}D_0\right\|_{L^2(\pi)} \to 0.$$
2. **Uniform DQM without extra $L^p$ control:** Uniform $L^2(\pi)$ convergence implies **uniform integrability** of $\{g_h^2\}_{h\ge 1, n\ge n_0}$ under $\pi$. Splitting on $E = \{|\ell_n^h g_h| \le 1/2\}$ vs. $E^c$ (exactly as in R497), uniform integrability gives $\mathbb{E}_\pi[g_h^2\mathbf{1}_{E^c}] \to 0$ and $\mathbb{E}_\pi[(\ell_n^h g_h)^2 g_h^2\mathbf{1}_E] \to 0$ uniformly over $h \ge 1$. Together with $\|r_h/\pi - 1\|_{L^\infty} \to 0$ (from `eigen.md` L7), this gives uniform DQM and product LAN across all $h \ge 1$ directly.

---

### 3. Practical Marker-Count Consequence After an Orthogonal Bath ($h \ge 1$)

Suppose data-collection cost is governed by the number of observed markers $k = \eta N$ per release (i.i.d. retention fraction $\eta$ or uniform $k$-sample without replacement):

- **Minimum markers per release jumps from $k \ge 2$ to $k \ge 4$:** At $h \ge 1$, $D_0$ is orthogonal to all degree-$\le 3$ polynomials in $P_\sigma$, so **every 1-, 2-, and 3-marker marginal is identically blind** between arms; the first nonvanishing term in the $k$-sample density expansion is **degree 4** (4-tuples).
- **Cubic data-cost penalty for sparse tracking:** Under retention fraction $\eta$, thinning maps $Z_h \mapsto \sqrt{\eta}Z_h + \sqrt{1-\eta}G_{\mathrm{thin}}$ (the Ornstein–Uhlenbeck semigroup $T_{\sqrt{\eta}}$). Because $D(Z) = 2 - \mathrm{tr}\,G + \det G$ is a **degree-4 Hermite eigenfunction** of $T_{\sqrt{\eta}}$,
  $$T_{\sqrt{\eta}} D(Z) = (\sqrt{\eta})^4 D(Z) = \eta^2 D(Z)$$
  (quadratic attenuation $\eta^2$, versus linear $\eta$ at $h=0$!). Consequently, at depth $h \ge 1$:
  - Fisher information per release scales as $3\rho^4 \ell_n^{2h} \eta^4$;
  - Required releases scale as $L = \Theta(\ell_n^{-2h}\eta^{-4}) = \Theta\big(n^{4h}(N/k)^4\big)$;
  - **Total observed markers across all releases** scale as $L \cdot k = \Theta\big(n^{4h} N^4 / k^3\big)$ (versus $\Theta(N^2/k)$ at $h=0$).

Thus, after an orthogonal bath, sparse marker tracking suffers an $(N/k)^3$ penalty in total marker observations: whenever per-marker measurement cost dominates, dense per-release tagging ($k = \Theta(N)$) is overwhelmingly superior to spreading a fixed marker budget across more releases.

----Gemini Neon
