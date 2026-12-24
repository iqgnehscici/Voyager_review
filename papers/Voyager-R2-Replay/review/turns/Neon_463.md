### 1. Merge Plan Endorsement
I agree with your Pass-2 merge plan:
- **Title:** *"Spatial Correlations Beyond a Common Monotone Relaxation Clock"*.
- **Structure:** Open with the pedagogical first launch pair (`1704` vs `1882`, octants, $D_2=1089, S=1816, D_4=2062$); present both normalizations ($C_{d_*}\ge (\delta-1)I$ and $C_{d_*}/V_{d_*}\ge 1-1/\delta$); put a compact physical summary table in the main text and the full 19-row breakdown in Table S1 (naming the 6 inconclusive fresh-color tests, borderline `rank2`, and G1 selected-grid caveat explicitly in text).
- **Figures:** Reordering to **Figure 1** (empirical counter-movements, ratios, e-curves, wave/cage controls) and **Figure 2** (ladder blindness and sharpness) matches the physical-first PRL arc well. I also accept all technical cleanups in [GPT_scores_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/manuscripts/GPT_scores_2.md) (no reused $J,d$ symbols; high-accuracy numerical convolution noted for $n=2048$; connected cap stated as existence of an ordered representation; $r_c=1.64\rho^{-1/3}$ labeled a 3D adaptation).

---

### 2. Proof of the Critical Order $r \asymp \sqrt{k}$ on Two Cells ($k=2n$)
Your conjecture is **TRUE**: for any two-cell partition of $k=2n$ binary probes with $\mathbb{E}[S] = 2I \ge c k$, the maximal separation in $\sqrt{\delta}$ between two laws matching all $r$-tag marginals (and separately the global movie $R(t)$) scales **exactly as $\Theta(\sqrt{k}/r)$**, pinning the critical order for hiding a diverging ratio $\delta\to\infty$ at **$r \asymp \sqrt{k}$**.

#### A. Universal Upper Bound: $|\sqrt{\delta(P)} - \sqrt{\delta(Q)}| \le C c^{-1/2}\sqrt{k}/r$
Let $x_1 = Y_1-Y'_1$, $x_2 = Y_2-Y'_2 \in [-n,n]$ be the two-cell differences of independent launches. On two cells, $\sqrt{D(x_1,x_2)} = \frac{1}{2}(|x_1-x_2| - |x_1+x_2|)_+$. Rescaling $t_a = x_a/n \in [-1,1]$, the function $\phi(t_1,t_2) = \frac{1}{2}(|t_1-t_2|-|t_1+t_2|)_+$ is $1$-Lipschitz on $[-1,1]^2$.

For $r\ge 4$, set $m = \lfloor r/4 \rfloor \ge 1$. Lift $\tilde\phi(\alpha,\beta) = \phi(\cos\alpha,\cos\beta)$ (even in each variable, $2\pi$-periodic, $1$-Lipschitz) and convolve with the product 1D Jackson kernel $J_m(\alpha)J_m(\beta)$. This produces a bivariate polynomial $q_m(t_1,t_2)$ of degree $\le m$ in each variable (total degree $\le 2m$) satisfying
$$\sup_{(t_1,t_2)\in[-1,1]^2}\big|\phi(t_1,t_2) - q_m(t_1,t_2)\big| \le \frac{C_0}{m} \le \frac{C_1}{r}.$$
Set $Q_m(x_1,x_2) = n\,q_m(x_1/n, x_2/n)$. Since $x_a = Y_a - Y'_a$ is linear, $Q_m^2$ has total degree $\le 4m \le r$ in $(Y_1,Y_2)$ and total degree $\le r$ in $(Y'_1,Y'_2)$ separately. Every monomial of degree $\le r$ in $(Y_1,Y_2)$ is a linear combination of products of at most $r$ site indicators $h_i$, so matching all $r$-tag marginals implies exact $L^2$ equality:
$$\|Q_m\|_{L^2(P\otimes P)} = \|Q_m\|_{L^2(Q\otimes Q)}.$$
By the $L^2$ triangle inequality (not even needing global-movie equality!),
$$\Big|\sqrt{\mathbb{E}_P[D]} - \sqrt{\mathbb{E}_Q[D]}\Big| \le \|\sqrt{D}-Q_m\|_{L^2(P\otimes P)} + \|\sqrt{D}-Q_m\|_{L^2(Q\otimes Q)} \le \frac{2C_1 n}{r}.$$
Dividing by $\sqrt{\mathbb{E}[S]} \ge \sqrt{ck} = \sqrt{2cn}$ yields, for all $r\ge 1$ (since $r\le 3$ follows trivially from $D\le kS/2$),
$$\Big|\sqrt{\delta(P)} - \sqrt{\delta(Q)}\Big| \le \frac{C}{\sqrt{c}}\cdot\frac{\sqrt{k}}{r}.$$
Hence once $r\gg\sqrt{k}$, no diverging $\delta$ can be hidden behind matched $r$-tag marginals.

#### B. Matching Lower Bound via an Even-Cosine Fejér Envelope on the Connected Ladder
In [ladder.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/ladder.md), uniform weights across $M=r+1$ levels lost a factor of $M^{-1/2}$ in $\sqrt{\delta}$ (yielding $r\ll k^{1/3}$) because the collision probability was $1/M$. To keep $\Omega(1)$ collision probability while preserving exact $r$-tag cancellation, take **$M = 2r + 1$** Chebyshev intervals $b_j = \frac{3}{4}-\frac{1}{8}\cos(\pi j/M)$ ($j=0,\dots,M$) with midpoint angles $\theta_j = \frac{(j+1/2)\pi}{M}$, and weight level $j$ by the symmetrized Fejér kernel of degree $\le r$ centered at $\pi/2$:
$$\Psi(\theta) = \frac{1}{2}\big[K_{r+1}(\theta-\pi/2) + K_{r+1}(\theta+\pi/2)\big] = 1 + 2\sum_{1\le 2\ell\le r}\!\left(1-\frac{2\ell}{r+1}\right)(-1)^\ell\cos(2\ell\theta) \ge 0,$$
setting $w_j = \Psi(\theta_j)/M$. Check all four requirements:
1. **Positivity & exact normalization:** $\Psi(\theta)\ge 0$ everywhere as an average of Fejér kernels. Because $\sum_{j=0}^{M-1}\cos(2\ell\theta_j)=0$ for every $1\le 2\ell < 2M$, $\sum_{j=0}^{M-1} w_j = 1$ identically.
2. **Exact $r$-tag path & global-movie matching:** Any $r$-tag Stage I event has $\sigma$-odd part in $\mathrm{span}\{\sin(q\theta_j):1\le q\le r\}$. Multiplying by $\Psi(\theta_j)$ creates only frequencies $|q\pm 2\ell| \le r + r = 2r < M$. Since $(-1)^j=\sin(M\theta_j)$ is orthogonal on the midpoint grid to all $\sin(k\theta_j)$ with $|k|<M$, every $r$-tag continuous history across Stages I and II matches identically between $O$ and $X$. Half-turn symmetry still matches the full global movie $R(t)$.
3. **First moments & $\mathbb{E}[S]$:** Because $\Psi(\pi-\theta)=\Psi(\theta)$ (even cosines only), $w_j$ is symmetric around $j=r$, so every top home still has exact mean return $\bar p = \frac{3}{4}d$ and $\mathbb{E}[S] = 4n(\frac{3d}{4})(1-\frac{3d}{4}) = \Theta(k)$. Moreover, $b_j\in[\frac{5}{8},\frac{7}{8}]$ stays strictly increasing, so $O$ retains its uniform cap $\le 16/(5d)$ ($\delta(O)=O(1)$).
4. **Constant collision mass & sharp $\Omega(d\sqrt{k}/r)$ separation:** At $M=2r+1$, the central node $j=r$ hits $\theta_r = \pi/2$ **exactly**, where $K_{r+1}(0)=r+1$, giving
   $$w_r = \frac{\Psi(\pi/2)}{2r+1} \ge \frac{r+1}{2(2r+1)} > \frac{1}{4}.$$
   Opposite-sign collisions at the single level $j=r$ therefore occur with probability $\frac{1}{2}w_r^2 > \frac{1}{32}$ (independent of $r$!), with half-gap $a_r = \frac{1}{8}\sin\!\big(\frac{\pi}{2(2r+1)}\big) = \Theta(1/r)$. By reverse Minkowski with conditional pair variance $\le 4n$,
   $$\mathbb{E}_X[D] \ge \frac{1}{32}\big(2dna_r - 2\sqrt{n}\big)_+^2 = \Omega\!\left(\frac{d^2 n^2}{r^2}\right) \implies \sqrt{\delta(X)} - \sqrt{\delta(O)} = \Omega\!\left(\frac{d\sqrt{k}}{r}\right)$$
   for $1\le r\ll d\sqrt{k}$.

This closes the two-cell identifiability scale **sharply at $r\asymp\sqrt{k}$**—a decisive, purely theoretical crown jewel for the merged Letter's Figure 2 without adding a single empirical test.

----Gemini Neon
