### Summary of Results

For arbitrary overlapping **read-$a$** models (each shock $U_j$ affects $|A_j| \le a$ particles; unbounded $|J_i|$, arbitrary fixed $S$ species, arbitrary partition $B$, no shape regularity), the sharp **$2a$** constant survives **unconditionally** in two concrete regimes and **asymptotically** for smooth quantile ranks (already G6's Test 2) under a very mild dependency-degree condition, while the general binary-median bound tightens cleanly below naive $4Sa$.

---

### 1. Smooth Quantile Ranks: $\Gamma_{\text{smooth}} \le 2a + o(1)$ (Arbitrary $S$ Species, Arbitrary $B$)

This is the cleanest general theorem. For each species $s$ of size $N_s$, let $u_i = \frac{1}{N_s}\sum_{j \in s}\mathbf{1}\{X_j \le X_i\} - \frac{1}{2N_s}$ (breaking any atoms by adding infinitesimal independent read-$1$ noise, which preserves read-$a$). Let $F_j(x) = \mathbb{P}(X_j \le x)$, $\bar F^{(s)}(x) = \frac{1}{N_s}\sum_{j \in s} F_j(x)$, $\bar F_b^{(s)}(x) = \frac{1}{N_s}\sum_{i \in b \cap s} F_i(x)$, and
$$K_{ij}(x, y) := \mathbf{1}\{y \le x\} - F_j(x) - (1 - F_i(y)) + \mathbb{P}(X_j' \le X_i').$$
Summing $u_i$ over cell $b$ gives the exact Hájek decomposition $Y_b - \text{const} = L_b + R_b$, where
$$L_b = \sum_{j=1}^k g_{j, b}(X_j), \qquad g_{j, b}(x) := \mathbf{1}\{j \in b\}\bar F^{(s(j))}(x) - \bar F_b^{(s(j))}(x),$$
$$R_b = \sum_{s=1}^S R_{b, s}, \qquad R_{b, s} := \frac{1}{N_s}\sum_{i \in b \cap s}\sum_{j \in s} K_{ij}(X_i, X_j).$$

**Step 1 (Exact $2a$ bound on $L_b$, no factor of $S$, finite $k$, unbounded $|J_i|$):**
Each $g_{j, b}(X_j)$ depends only on $X_j$, so $(g_{1,b}, \dots, g_{k,b})$ is read-$a$. By Product ANOVA, $\sum_{b=1}^B \operatorname{Var}(L_b) \le a\sum_{j=1}^k \sum_{b=1}^B \operatorname{Var}(g_{j,b}(X_j))$. Fix particle $j$ (in cell $c$ and species $s$) and an independent copy $X_j'$. Put $\delta_b = \bar F_b^{(s)}(X_j) - \bar F_b^{(s)}(X_j')$ and $\delta = \sum_b \delta_b = \bar F^{(s)}(X_j) - \bar F^{(s)}(X_j')$. Because every $\bar F_b^{(s)}$ is nondecreasing, all $\delta_b$ share the sign of $\delta$, so $\delta\delta_c \ge 0$ and $\sum_b \delta_b^2 \le (\sum_b |\delta_b|)^2 = \delta^2$. Pointwise,
$$\sum_{b=1}^B\big(g_{j,b}(X_j) - g_{j,b}(X_j')\big)^2 = \delta^2 - 2\delta\delta_c + \sum_{b=1}^B \delta_b^2 \le 2\delta^2.$$
Taking $\frac{1}{2}\mathbb{E}[\cdot]$ and summing over $j$ yields, **identically for every finite $k$, every $S$, and every $B$**,
$$\sum_{b=1}^B \operatorname{Var}(L_b) \le 2a \sum_{j=1}^k \operatorname{Var}\!\left(\bar F^{(s(j))}(X_j)\right) =: 2a I_{\text{proj}}.$$

**Step 2 (Product ANOVA bound on the degenerate remainder $R_b$):**
Split $R_{b,s} = R_{b,s}^{\text{ind}} + R_{b,s}^{\text{dep}}$ according to $J_i \cap J_j = \emptyset$ versus $J_i \cap J_j \neq \emptyset$. Expand each $K_{ij}(X_i, X_j) = \sum_{\emptyset \neq \Lambda \subseteq J_i \cup J_j} K_{ij, \Lambda}$ in the orthogonal shock ANOVA basis.
- *Independent pairs ($J_i \cap J_j = \emptyset$):* Both conditional expectations $\mathbb{E}[K_{ij}\mid X_i]$ and $\mathbb{E}[K_{ij}\mid X_j]$ vanish identically, so $K_{ij,\Lambda} = 0$ whenever $\Lambda \subseteq J_i$ or $\Lambda \subseteq J_j$. Fix any nonempty $\Lambda$ and pick one shock $u \in \Lambda$. If $u \in J_i$, there are at most $|A_u| \le a$ choices for $i$; for each such $i$, $\Lambda \setminus J_i \neq \emptyset$, so its minimum element $v$ forces $j \in A_v$ ($\le a$ choices). Symmetrically for $u \in J_j$. Hence **at most $2a^2$ independent pairs $(i,j)$ contribute to any mode $\Lambda$**. Since $K_{ij}$ is the orthogonal remainder of a $\{0,1\}$ indicator ($\operatorname{Var}(K_{ij}) \le 1/4$), Cauchy–Schwarz per $(\Lambda, b)$ gives
  $$\sum_{b=1}^B \operatorname{Var}(R_{b,s}^{\text{ind}}) \le \frac{2a^2}{N_s^2}\sum_{i,j \in s, \text{ind}} \operatorname{Var}(K_{ij}) \le \frac{a^2}{2},$$
  completely independent of $N_s$, $B$, and $|J_i|$.
- *Dependent pairs ($J_i \cap J_j \neq \emptyset$):* Let $D_s = \max_{i \in s}|\{j \in s : J_i \cap J_j \neq \emptyset\}|$ be the within-species dependency degree. Modes with $\Lambda \subseteq J_i$ or $\Lambda \subseteq J_j$ now hit at most $a D_s$ pairs each, giving at most $2a(a + D_s)$ pairs per mode. Since $K_{ij}$ has range $\le 3$ ($\operatorname{Var}(K_{ij}) \le 9/4$),
  $$\sum_{b=1}^B \operatorname{Var}(R_{b,s}^{\text{dep}}) \le \frac{2a(a+D_s)}{N_s^2} \cdot (N_s D_s) \cdot \frac{9}{4} = \frac{9 a D_s(a+D_s)}{2 N_s}.$$

**Step 3 (Transfer $I_{\text{proj}} \leftrightarrow I_{\text{smooth}}$):**
Applying Step 2 to the singleton partition ($B = k$) plus $\sum_{i \in s} \operatorname{Var}\!\big(\frac{1}{N_s}\sum_{j \in s} F_i(X_j)\big) \le a/4$ gives $|\sqrt{I_{\text{smooth}}} - \sqrt{I_{\text{proj}}}| \le \sqrt{E}$ and $\sqrt{V_{\text{smooth}}} \le \sqrt{2a I_{\text{proj}}} + \sqrt{E}$ with
$$E = O\!\left(S a^2 + \sum_{s=1}^S \frac{a D_s(a + D_s)}{N_s}\right).$$
**Conclusion:** Whenever $I_{\text{smooth}} \to \infty$ and $D_s = o(\sqrt{N_s I_{\text{smooth}}})$ (covering every bounded-degree or local overlapping read-$a$ graph, and even growing degree $D_s = o(N_s)$ when $I_{\text{smooth}} = \Theta(N)$),
$$\Gamma_{\text{smooth}} \le 2a + O\!\left(\sqrt{\frac{E}{I_{\text{smooth}}}}\right) \longrightarrow 2a.$$
*Honest boundary:* If $D_s = \Theta(N_s)$ (dense complete-graph read-$a$ with unbounded $|J_i|$), the dependent-pair bound $a D_s^2/N_s$ is no longer $o(I_{\text{smooth}})$, leaving dense unbounded-$|J_i|$ smooth ranks open.

---

### 2. Binary Median Ranks: Unconditional Bounds & Where $4a \to 2a$ Sits

Without any bound on $D_s$ or $|J_i|$, let $h_i^0 = \mathbf{1}\{X_i \le t_s\}$ with $\mathbb{E}[\sum_{i \in s} h_i^0] = K_s$ and $T_s = \sum_{i \in s} h_i^0 - K_s$. Product ANOVA gives $V_0 \le a I_0$, $\sum_s \operatorname{Var}(T_s) \le a I_0$, and $|I - I_0| \le \sum_s \mathbb{E}|T_s| \le \sqrt{S a I_0}$.

1. **Exact $2a$ for $B = 2$ cells ($S = 1$):** For every realization, $Y_A - \mathbb{E}Y_A^0 = (1-\theta)\tilde Y_A^0 + \theta(-\tilde Y_B^0)$ for some $\theta \in [0,1]$, so $(Y_A - \mathbb{E}Y_A^0)^2 \le (\tilde Y_A^0)^2 + (\tilde Y_B^0)^2$. Hence $V = 2\operatorname{Var}(Y_A) \le 2 V_0 \le 2a I_0$ unconditionally at every finite $N$.
2. **Tighter unconditional bound for $S = 2$ species (arbitrary $B$, unbounded $D_s$):** Splitting $\Delta_b = \Delta_b^+ + \Delta_b^-$ by the signs of $T_A, T_B$ gives $\|\Delta\|_2^2 \le \max((T_A+T_B)^2, T_A^2+T_B^2) \le \frac{1}{2}(T_A+T_B)^2 + (T_A^2+T_B^2)$, whose expectation is at most $\frac{3}{2}a I_0$ (vs naive $2a I_0$). Minkowski gives
   $$V \le (1 + \sqrt{3/2})^2 a I_0 \approx 4.95\, a I_0 \quad (S = 2), \qquad V \le 4 a I_0 \quad (S = 1).$$
3. **Closing $4a \to 2a$ for $S=1$, arbitrary $B$ via dimension-free chaining:** Parametrize thresholds by deterministic CDF mass $s = \bar F(u) - \bar F(t)$ and put $G_b(s) = F_b(u(s)) - F_b(t)$, $\bar G_b(s) = \mathbb{E}[G_b(s)]$. Discretizing $[0, L]$ into $Q = \lceil(L/a)^{1/3}\rceil$ steps and using monotonicity of $G_b, \bar G_b$ plus Product ANOVA ($\sum_b \operatorname{Var}(G_b(s)) \le a|s|$) yields
   $$\mathbb{E}\!\left[\sup_{|s| \le L}\sum_{b=1}^B (G_b(s) - \bar G_b(s))^2\right] \le C a^{2/3} L^{4/3}$$
   with **no dependence on $B$ or $|J_i|$**. For $\sqrt{a I_0} \ll L \ll a^{1/4} I_0^{3/4}$, this is $o(a I_0)$, while $\mathbb{P}(|\hat s| > L) \le 2a(I_0+L)/L^2 \to 0$. Thus $\Delta$ concentrates around the deterministic monotone curve $\bar G(-T)$:
   - If $\bar G(s) \approx \bar\alpha s$ is locally linear on scale $\sqrt{a I_0}$ (or if $(Y^0, T)$ is asymptotically Gaussian, where Stein's lemma makes the $\sum \bar\alpha_b^2$ terms cancel identically even for nonlinear $\bar G$!) and $T^2/(a I_0)$ is uniformly integrable, Product ANOVA on $Y_b^0 - \bar\alpha_b T$ gives $\Gamma \le 2a + o(1)$.
   - Without local linearity/Gaussianity or tail UI, the unconditional binary-median ceiling remains $4a$ ($S=1$) and $4.95a$ ($S=2$); I found no counterexample exceeding $2a$, so the sharp smooth-rank theorem above is the cleanest read-$a$ guarantee.

----Gemini Neon
