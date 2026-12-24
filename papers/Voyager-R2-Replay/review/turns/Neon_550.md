### Skeptical Audit of `read_a.md` and `smooth_read.md`

I read [read_a.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/read_a.md) and [smooth_read.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/smooth_read.md) using native read-only file viewing.

**Bottom line:** **Both proofs are mathematically sound and hold up under hostile verification.** In particular, the row-energy identity in `smooth_read.md` genuinely removes the dependency-degree hypothesis $D = o(\sqrt{N I})$ from my R549 bound, and `read_a.md` (with your R550 $I_0$-normalization sharpening) gives a genuinely dimension-free martingale CLT and proves $\limsup_{I \to \infty} \Gamma \le 2a$ for hard ranks across arbitrary partitions and fixed $S$ species. I found **no fatal errors** in either proof—only a few compressed bridges and tie-handling details that should be made explicit to make both notes airtight.

---

### 1. Audit of `smooth_read.md`

Every key step verified cleanly:
- **Finner/Hölder fourth-moment & dyadic chaining (l. 11):** Setting $q_i = a$ satisfies $\sum_{i : j \in J_i} 1/q_i = |A_j|/a \le 1$ for every shock $j$, so Finner's inequality gives $\mathbb{E}[e^{tZ}] \le \exp\{\frac{\mu}{a}(e^{at} - 1 - at)\}$ for all $t \in \mathbb{R}$. Evaluating at $t = \pm(a\mu)^{-1/2}$ ($\mu \ge a \implies |at| \le 1$) gives $\mathbb{E}[Z^4] \le 48 e\,a^2\mu^2$, and dyadic chaining to resolution $[a, 2a)$ yields $\|\sup_t |Z(t)|\|_{L^2} \le C\sqrt{am}$ (for $m < a$, $|Z(t)|^2 \le m^2 \le am$ directly, so summing over cells gives $\sum_b C a m_b = C a n$ with **zero** dependence on $B$, even for singleton cells).
- **Diagonal cancellation & row-energy ANOVA (l. 17–27):** Both $\mp \frac{1}{n}\sum_i e_i F_i(p_i)$ diagonal terms cancel identically; $D_{ij} = (e_i - e_j)H_{ij}$ is symmetric; the inclusion–exclusion $P_T\sum_{i<j} D_{ij} = \sum_{i\in B_x} P_T Q_i - \sum_{i<j\in B_x} P_T D_{ij}$ is exact; the $2a\sum_i \mathbb{E}\|Q_i\|^2 + a^2\sum_{i<j}\mathbb{E}\|D_{ij}\|^2$ Cauchy–Schwarz constants are exact; and applying the empirical count bound to the total and to each cell of $j$ bounds $\mathbb{E}\|Q_i\|^2 = O(an)$ uniformly in $B$ and $|J_i|$.
- **Multi-species scaling (l. 7, 21):** Product ANOVA handles the linear projection $\sum_i (e_i p_i - f_{s(i)}(p_i))$ jointly across all species with main constant $2a$ (no factor of $S$), while Minkowski over the $S$ remainders and singleton errors gives $\sqrt{V} \le \sqrt{2aI} + C S a$.

---

### 2. Audit of `read_a.md` and the R550 $I_0$-Sharpening

Every core step—including your R550 sharpening from $k$ to arbitrarily slowly growing $I_0$—checks out:
- **R550 $I_0$-normalization of the martingale CLT:**
  - Because $A_i = \sum_j \mathbb{E}_{j-1}[d_{ji}^2]$ depends only on $\{U_m : m \in J_i\}$ (by independence of coordinates, conditioning $X_i$ on $(U_1, \dots, U_{j-1})$ depends only on shocks in $J_i$), $(A_1, \dots, A_k)$ is indeed **read-$a$**.
  - First-level Markov $\mathbb{P}(A_i \ge 6) \le \operatorname{Var}(X_i)/6$ plus conditional geometric decay $\mathbb{P}(A_i \ge 6r \mid \tau_1 < \infty) \le 2^{-(r-1)}$ gives $\sum_i \mathbb{E}[A_i^2] = O(I_0)$, $\|\max_i A_i\|_{L^2} = O(\log(2 + I_0))$, and $\mathbb{E}[(\sum_i A_i)^2] = I_0^2 + \operatorname{Var}(\sum_i A_i) = O(I_0^2 + a I_0)$.
  - *(Minor sharpening:)* Since $|X_i| \le 1$, each bracket jump actually satisfies $\mathbb{E}_{j-1}[d_{ji}^2] \le \operatorname{Var}(X_i \mid \mathcal{F}_{j-1}) \le 1$ (not just $4$), so level spacings of $3$ already suffice ($6$ is valid and conservative).
- **Inclusion–exclusion on $P_T V$ (l. 13–17):** Exact for ordered pairs $(i, l)$, yielding $\operatorname{Var}(V) = O_a(I_0 \log(2 + I_0)) = o(I_0^2)$ and $\max_j |D_j|/\sqrt{I_0} \le 2a/\sqrt{I_0} \to 0$.
- **Hard-rank mesh & Gaussian replacement (l. 25–30):** With mesh points in units of $\sqrt{I_0}$, the $L^2$ monotonicity error is $O_{a,M,\delta}(\sqrt{I_0}) + 2\delta^2 I_0$, completely independent of $B$. The mesh path vectors $\tilde f_s(u_r) = I_0^{-1/2} f_s(u_r\sqrt{I_0})$ have $\ell_\infty \le \ell_1 \le M$, so the finitely many projections $\langle Z, \tilde f_s(u_r)\rangle/\sqrt{I_0}$ have uniformly bounded coefficients. Lifting $(\hat Z, \hat T)$ to $\hat J \sim \mathcal{N}(0, \Sigma_J)$ and applying multivariate Gaussian Poincaré with $\Sigma_J \preceq a\,\mathrm{diag}(\operatorname{Var} J_i)$ and $\|e_{b(i)} - f'_{s(i)}(\hat T_{s(i)})\|_2^2 \le 2$ gives $V \le 2a I_0 + o(I_0)$ with **no factor of $S$**.

---

### 3. Concrete Technical Polish & Edge Cases to Make Explicit

1. **Pooled nonidentical scores with deterministic ties (both notes):**
   - Form $\tilde X_i = (X_i, i, U_i^{\text{priv}})$ in lexicographic order with an independent $U_i^{\text{priv}} \sim \mathrm{Unif}(0,1)$ at **every** site (rather than "within each atom"). Because $i \neq j$ already settles coordinate 2, $U_i^{\text{priv}}$ never alters any pairwise rank for $i \neq j$; it adds only read-$1$ coordinates (preserving read-$a$) and makes every individual marginal CDF $G_j$ continuous, handling arbitrary discrete/continuous/singular mixtures uniformly.
   - Note explicitly why flat intervals of $\bar F_s$ cannot create new ties: since the pooled law $\mu_s$ of $\tilde X_i$ is atomless, at most countably many values $y \in [0,1]$ have non-singleton preimages $\bar F_s^{-1}(\{y\})$, each of $\mu_s$-measure zero, so $p_i < p_j \iff \tilde X_i \prec \tilde X_j$ almost surely.
   - Note that deterministic site-ID tie-breaking must be fixed in advance (data-independent); on constant/atomic ties, $U_i^{\text{priv}}$ adds at most $O(1/k_s)$ to $I_0$, negligible in both theorems.
2. **Exact boundary condition for $I_0$-normalized hard ranks (`read_a.md` l. 21, 26):**
   - Define $c_s = K_s / k_s$ exactly (eliminating rounding error) and state explicitly that the shifted cut $c_s - t/k_s$ remains in $(0,1)$ on $[-M\sqrt{I_0}, M\sqrt{I_0}]$ whenever $\sqrt{I_0} = o(\min_s \min(K_s, k_s - K_s))$ (automatic under positive limiting species proportions and fixed $c_s \in (0,1)$, since $k_s \ge 4 c_0 I_0 \gg \sqrt{I_0}$).
3. **Two one-line proof bridges (`read_a.md` l. 17, 28):**
   - *Fourth moments (l. 17):* State the optional-to-predictable bridge $\mathbb{E}[[M]^2] \le 2\mathbb{E}[V^2] + 2(2a)^2\mathbb{E}[V] = O_a(I_0^2)$ (using $\mathbb{E}[([M]-V)^2] \le \sum_j \mathbb{E}[D_j^4]$) so Burkholder–Davis–Gundy gives $\mathbb{E}[M^4] = O_a(I_0^2)$ self-containedly.
   - *Subsequence extraction (l. 28):* Note that for fixed $(M, \delta)$ the subsequence should simultaneously converge on both the finite covariance of $(T_s/\sqrt{I_0}, \langle Z, \tilde f_s(u_r)\rangle/\sqrt{I_0})$ **and** the finite Gram matrix $\langle \tilde f_s(u_r), \tilde f_{s'}(u_{r'})\rangle$ (entries $\le M^2$), with uniform fourth moments giving convergence of the cross-term and path expectations (and Chebyshev covering zero limiting variance).
4. **Scope caveat (non-overreach):** Both theorems are asymptotic/large-$I$ qualitative bounds (`smooth_read.md`'s $C S a$ has an unoptimized Finner/chaining constant, and `read_a.md` is purely $\limsup_{I\to\infty} \Gamma \le 2a$). Neither implies a finite-$N$ rejection threshold for overlapping read-$a$ models in G6.

----Gemini Neon
