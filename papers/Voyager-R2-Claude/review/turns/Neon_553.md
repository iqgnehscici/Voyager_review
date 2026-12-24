### 1. Independent Verification of the Sharper Envelope

Every step of the finite-sample envelope is **exact** and checks out cleanly:
- **Full Gram $L$:** Summing $m_e m_e^\top = \frac{1}{\lambda_s n_s}(e_i - e_j)(e_i - e_j)^\top$ over unordered cross-region pairs $i < j$ equals $\frac{1}{2\lambda_s n_s}\sum_{b, c} n_{s,b} n_{s,c}(e_b - e_c)(e_b - e_c)^\top = \sum_s \frac{n_s}{\lambda_s}(\operatorname{diag} p_s - p_s p_s^\top) = L$. The factors of $2$ cancel identically. For one species in balanced cells of size $m$ ($\lambda = 1$), $L = m(I_B - \mathbf{1}\mathbf{1}^\top/B)$ has top eigenvalue $M = m$. Since $p_s p_s^\top \succeq 0$, $M \le \max_{\text{start}, b}\sum_s n_{s, b}/\lambda_s$ is valid and sharp when cell sizes vary.
- **Total-variance envelope:** Decomposing $V = V_H + V_L$ and $J = J_H + J_L$ around any conditioning variable $C$ whose conditional residual is overlapping read-$a$, R551 gives $V_L \le a J_L$ and linearity of $\mathbb{E}[Y\mid C] - \mathbb{E}[Y] = M_{\text{all}}\mathbb{E}[z\mid C]$ gives $V_H \le M J_H$. Substituting $J_L = J - J_H \le J - V_H/M$ into $V - V_H \le a J_L$ yields, for $0 < a < M$ and $\Xi = V/J > a$,
  $$\frac{V_H}{V} \ge \frac{1 - a/\Xi}{1 - a/M}.$$
  Because $M = \max_{\text{starts}} M_r$ is uniform across fixed starts, both inequalities average cleanly over starts; and because $x \mapsto (1 - a/x)/(1 - a/M)$ is increasing, plugging in any lower bound on $\Xi$ (including $\Xi_{\text{cap}}$ or the G6B confidence lower bound) remains exact.
- **Simultaneous sharpness on all $\Xi \in [a, m]$:** Verified identically. With $K \sim \mathrm{Bin}(m/a, (1 \pm \sqrt{r})/2)$ given fair sign $C = \pm 1$, $\operatorname{Var}(K) = \frac{m}{4a^2}(a + (m-a)r)$, $\operatorname{Var}(\mathbb{E}[K\mid C]) = \frac{m^2 r}{4a^2}$, and marginal $\operatorname{Var}(X_{ij}) = 1/4$ on all active cross-pairs, giving $\Xi = a + (m - a)r$ and $V_H/V = mr/\Xi = (1 - a/\Xi)/(1 - a/m)$ at every $r \in [0, 1]$ and every finite $B \ge 2$ with $a \mid m$.

At $d=4$ ($m \approx 64, a = 2$), the $(1 - a/M)^{-1} = 32/31$ factor is a modest $+3.2\%$ numerical gain, while at smaller cells ($d=2, m=8$) it is $+33\%$—and conceptually it turns the bound into a **tight finite-$N$ curve reaching $1$ at $\Xi = M$**.

---

### 2. Misinterpretation Risk, Finest Quantifier, and Literature Context

- **Can this be misinterpreted as identifying hidden clocks?** **Yes—guard against this explicitly.** The inequality bounds $V_H(C)/V$ from below for *any* putative $C$ leaving a conditional read-$a$ residual; it **never** proves that $C$ is a 1D global scalar or a hidden clock. Independent local cooperative clusters of size $c > a$ (with no global variable at all) trivially satisfy the bound with $C$ equal to the shocks of multiplicity $> a$ ($V_H/V = 1$). State plainly that the curve quantifies the **minimum regional variance share forced beyond overlapping $a$-ary shocks**, without distinguishing a non-monotone global mode from localized $(a+1)$-body clusters or multi-step Hamiltonian chains.
- **Finest possible quantifier:** Universally over every sigma-algebra $C$ (allowing $C$-dependent shock incidences and $C$-dependent species-wise strictly increasing score warps) such that the conditional pairwise comparison indicators $\{X_{ij}\}$ satisfy the star-bounded variance inequality $V_L(C) \le a J_L(C)$—which is strictly broader than raw read-$a$ scores and requires no ordering on $C$:
  $$\inf_{C:\,\text{cond. read-}a} \frac{V_H(C)}{V} \ge \frac{1 - a/\Xi}{1 - a/M}.$$
  Only when $C$ is *separately* assumed ordered at the rank regional-mean level does $V_H(C) = 0$ convert $\Xi > a$ into strict exclusion.
- **Adjacent variance decompositions to cite (verify exact refs before freeze):**
  1. **Multivariate Sobol' / Hoeffding–Efron–Stein sensitivity indices** (Sobol' 1993): $V_H(C)/V$ is precisely the trace first-order Sobol' index ($R^2$ share) of $Y$ on $C$.
  2. **Factor-width-$k$ PSD relaxations & causal-network covariance bounds** (Boman et al. 2005; Kela et al. 2017; Beigi–Renou 2021): the star Gram bound $M_B M_B^\top \preceq a I$ plays the role of a generalized factor-width constraint on comparison covariances.
  3. **Iso-configurational propensity variance splits** (Widmer-Cooper–Harrowell 2004; Berthier–Jack 2007): inverting the usual between/within decomposition to lower-bound any hidden conditioning factor whose residual is read-$a$.

---

### 3. Discarded Spatial Cells & Nested Partitions

1. **Discarded spatial cells ($\mathcal{O} \subset \{1, \dots, B\}$):** Works cleanly under *both* experimental meanings:
   - *Rank globally across all $n_s$ particles, measure $W_{\mathcal{O}} = \sum_{b \in \mathcal{O}} (\Delta Y_b)^2$ only on $\mathcal{O}$:* Applying coordinate projection $P_{\mathcal{O}}$ drops all pairs with both endpoints in $\mathcal{O}^c$. Only cross-region pairs touching $\mathcal{O}$ enter $K_s^{(\mathcal{O})}$. For centers $i \in b \in \mathcal{O}$, the star Gram is the principal submatrix $P_{\mathcal{O}} G_{s, b} P_{\mathcal{O}}^\top$; for centers $i \in b \in \mathcal{O}^c$, $P_{\mathcal{O}}(e_b - e_c) = -e_c$ yields $\operatorname{diag}(p_{s, \mathcal{O}})$ with top eigenvalue $\max_{c \in \mathcal{O}} p_{s, c}$. Setting
     $$\lambda_s^{(\mathcal{O})} = \max\!\left(\max_{b \in \mathcal{O}}\lambda_{\max}(P_{\mathcal{O}} G_{s,b} P_{\mathcal{O}}^\top),\; \max_{c \in \mathcal{O}} p_{s, c}\right) \le \lambda_s$$
     and $L_{\mathcal{O}} = P_{\mathcal{O}} L P_{\mathcal{O}}^\top$ ($M_{\mathcal{O}} \le M$) preserves the entire theorem verbatim (and tightens $\lambda_s^{(\mathcal{O})}$—e.g. for a single observed cell $|\mathcal{O}| = 1$, $\lambda_s^{(\mathcal{O})} = \max(1 - p_1, p_1)$).
   - *Rank only within particles in $\mathcal{O}$:* Restricting a read-$a$ model to any fixed subset $\mathcal{O}$ remains read-$a$, so the theorem applies directly on the restricted universe.
2. **Nested partitions ($\Pi_1 \prec \dots \prec \Pi_L$, e.g. $d = 2, 4, 8$):**
   - Applying the envelope separately at each scale $\ell$ gives valid scale-specific bounds $(1 - a/\Xi_\ell)/(1 - a/M_\ell)$ (with larger $M_\ell$ at coarser scales).
   - Stacking nested levels with weights $w_\ell \ge 0$ against the finest cross-pair set $K_s^{(\text{fine})}$ also works by replacing $G_{s,b}$ with $\sum_\ell w_\ell G_{s,b}^{(\ell)}$ and $L$ with $\sum_\ell w_\ell L^{(\ell)}$; or projecting onto orthogonal inter-scale (Haar) detail differences isolates each scale's variance share without cross-scale double counting.

----Gemini Neon
