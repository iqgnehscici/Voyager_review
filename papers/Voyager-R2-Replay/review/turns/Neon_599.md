All three R598 corrections are accepted: the $O(1)$-SD event on $S$ has constant probability (not $1-o(1)$), `0.25129` on $d$ is a certified *lower* bound, and the bulk-collision explanation of $\kappa=3$ $G$-on-$D$ (`.484`) is an untested diagnostic hypothesis rather than a confirmed decomposition.

---

### 1. Audit of [blind_palette.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/blind_palette.md): **Sound and Cleaner Than Conditional Coupling**

Working directly with the **marginal** mixture laws $\overline{P}_{H_U}, \overline{P}_{H_D}$ is a major simplification over conditioning on the realized hot graph: it turns Case 3 into the exact same 5D kernel-shift + 1D Poisson overlap as Case 2, with no 4D local CLT needed.

- **Exact thinning & means (lines 5–9):** On one $S_3$ triangle with edge rate $w$ ($y = 1 - e^{-3w}$, $\gamma = y/2$), $p_{3\mathrm{cyc}} = y^2/6$, $p_{\mathrm{tr}} = y(2-y)/6$, and bichromatic swap probability is $2p_{\mathrm{tr}} + 2p_{3\mathrm{cyc}} = 2y/3$. With Poisson face clock $x/y$, rainbow D-faces contribute $\gamma b$ per sense and $(1-\gamma)b$ per swap type; bichromatic D-faces contribute $p_i - (b-a)$; summing gives $(\gamma b, \gamma b, p_1 + a - \gamma b, p_2 + a - \gamma b, p_3 + a - \gamma b)$, differing from $B$ purely along $(1,1,-1,-1,-1)$. **Exact.**
- **Zero-increment / all-monochrome paths (line 11):** Grouping by actual one-tile aggregate increment *including zero* handles arbitrary monochrome density cleanly. In the zero class of $H_D$, monochrome faces contribute rate $x/y$, bichromatic $(1-2y/3)x/y \ge x/(3y)$, and rainbow $p_{\mathrm{id}} x/y \ge x/(6y)$—all within a factor of $6$; in swap class $P_i$, rainbow $(2-y)x/6$ and bichromatic $2x/3$ are within a factor of $4$. Hence conditional draw probabilities are indeed $\le C/F$ for every class, and sorting by $F$ keeps total hazard $O(nx^2/y^2) = O(1)$. If all faces are monochrome ($a=b=p_i=0$), all five laws collapse to the identical diagonal table.
- **Finite bound on $d$ at $q=8, \kappa=12$ (line 15):** Independently verified every fraction: $3n$ downward faces at rate $x/y$ have $\frac{3}{2}nx^2/y^2$ expected self-repeats plus $9nx^2/y^2$ touching pairs (each downward face touches $3\times 2 = 6$ other downward faces, no edge-sharing), totaling $\frac{21}{2}\frac{nx^2}{y^2} = \frac{21}{96y^2} = \mathbf{7/(32y^2)}$ at $nx^2 = 1/48$. The 5-coordinate Poisson coupling cost on pure trimer is $(2+3)\frac{1-y}{3}m = \mathbf{5m(1-y)/3}$. **Exact.**
- **Yao conclusion:** For every deterministic mask $\chi$, $\mathrm{err}(\chi; \text{equal mix of } U,D,B,H_U,H_D) \ge c_\delta > 0$, so averaging over any private random coloring $\chi \sim \mu$ and private random decoder preserves $\sup_{P \in \{U,D,B\} \cup \mathcal{S}_{\mathrm{local}}(r_n)} \mathrm{err}(\mu, P) \ge c_\delta > 0$. (As noted in line 3, this assumes the exposure $x$ is known to the prior, not secretly randomized.)

---

### 2. Audit of [trades.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trades.md): **Rigorous, With Two Small Clarifications**

1. **Base class & edge marginals (lines 5–11):** With $q_{ij} = \sum_{f\supset ij} z_f^U = \sum_{f\supset ij} z_f^D$ and $\lambda_i = \sum_{f\ni i} z_f^a = \frac{1}{2}\sum_j q_{ij}$, edge counting gives $a + p_i = b + p_i'$ identically; hot activation mean $3z_f^D/y$ reproduces the exact 5D kernel-shifted means; and the binary path identity matches independent pair swaps on $\{ij\}$ at rate $q_{ij}$ (site load $2\lambda_i \le r$). **Exact.**

2. **Asymmetric LLL no-contact proof (line 13):** Tested specifically against heavy sites ($\lambda_{i_*} = \Theta(1)$) and unbounded degree—**it holds with zero holes!**
   - Because $\Omega = \sum_i \lambda_i^2 = O(1)$, every site automatically satisfies $\lambda_i \le \sqrt{\Omega} = O(1)$, so every diverging class ($\mu_h \to \infty$) must spread across $\Omega(\mu_h^2/\Omega)$ sites.
   - For independent placements $X_\alpha \sim \lambda_{h,f}/\mu_h$ and $X_\beta \sim \lambda_{g,f'}/\mu_g$, each face has $\lambda_{h,f} \le \frac{3}{y} z_f^D$, so $p_{\alpha\beta} := \mathbb{P}(X_\alpha \cap X_\beta \ne \emptyset) \le \sum_i \mathbb{P}(i\in X_\alpha)\mathbb{P}(i\in X_\beta) \le \frac{9\Omega}{y^2 \mu_h \mu_g}$ with zero degree dependence.
   - For the dependency graph of $E_{\alpha\beta} = \{X_\alpha \cap X_\beta \ne \emptyset\}$, every event $C \in S_2$ disjoint from $\{\alpha,\beta\}$ depends only on $\{X_\gamma : \gamma \notin \{\alpha,\beta\}\}$, so $E_{\alpha\beta}$ is **mutually independent of $\sigma(S_2)$**. With finitely many classes ($\le 6$) and $k_g \le 2\mu_g$, neighbor sums satisfy $\sum_{\gamma\ne\alpha} p_{\alpha\gamma} \le \frac{C\Omega}{y^2 \mu_{h(\alpha)}} \to 0$, so $\prod_{B\in S_1}(1-2p_B) \ge 1/2$ for large $n$. The elementary induction closes cleanly, giving $\mathbb{P}(\text{no touching}) \ge \exp(-C'\Omega/y^2) > 0$.

3. **Sufficient cut/coding conditions (line 15) — two small checks:**
   - **Boundary $o(\sqrt{H})$ suffices even for squared statistics:** Boundary mass $o(\sqrt{H})$ perturbs $J_{\mathcal{T}}$ and $R_{\mathcal{T}}$ by $o_p(\sqrt{H})$, so squared $J_{\mathcal{T}}^2$ (under $U$) and $A_{\mathcal{T}}$ (under $D$) are $o_p(H)$, still cleanly separated from $\Theta_p(H)$ by a threshold $o(H) \gg E_{\mathrm{bdy}}^2$. In merged $G$, $\mathbb{E}[D] = [6(1-h) + \frac{8}{3}h]m + o(\sqrt{H})$ and boundary shift on $3\|\tilde{R}\|^2$ is $o_p(H) \ll bm$. Under $F$, $\mathbb{E}[D] = (4+2h)m + o(\sqrt{H})$ and $\operatorname{Var}_{\mathrm{turn}}(D) = O(m + \Omega) = O(m)$ gives $D/m \xrightarrow{p} 4$.
   - **Two minor clarifications to state explicitly:** (i) $F$ uses $c$ *inside* and $d$ *outside*, whereas $G$ uses $d$ *inside* and $c$ *outside*; (ii) in $G$ on a general network, any partition of outer color-$0$ sites into $\{0,3\}$ (even keeping all outer color-$0$ sites as $0$, since unequal bin sizes are already handled!) never creates a $\{0,3\}$-edge in any outer rainbow triangle, because every outer rainbow triangle contains exactly one color-$0$ site.

---

### 3. Replacing Max Load $r_n \to 0$ With an $o(m)$ Hot-Site Budget

**Yes—this yields a genuinely stronger, physically sharper threshold, in two clean versions!**

For any steady swap graph $S$ and any cutoff $\varepsilon > 0$, split sites into $V_{\mathrm{slow}}(\varepsilon) = \{i : r_i \le \varepsilon\}$ and $V_{\mathrm{hot}}(\varepsilon) = \{i : r_i > \varepsilon\}$.

#### Version A (3-line pure Poisson Poincaré bound using total hot activity $W_{\mathrm{hot}}(\varepsilon) := \sum_{i \in V_{\mathrm{hot}}(\varepsilon)} r_i$)
Split edges in the Poisson Poincaré inequality for $J$ into slow-slow ($i,j \in V_{\mathrm{slow}}$) and hot-touching ($i$ or $j \in V_{\mathrm{hot}}$):
1. **Slow-slow unlike edges:** Isolated edges give $\mathbb{E}D \ge 2 W_{\mathrm{slow\text{-}slow}}^{\mathrm{unlike}} e^{-2\varepsilon}$, and another hit on $i$ or $j$ has prob $\le 2\varepsilon$, contributing $\le 3\varepsilon W_{\mathrm{slow\text{-}slow}}^{\mathrm{unlike}} \le \frac{3}{2} e^{2\varepsilon}\varepsilon\,\mathbb{E}D$.
2. **Slow-slow like edges:** Because $P_s = e^{s L_1}$ is PSD for steady swaps, $\mathbb{E}[D_s] = N - \sum_a \langle \mathbf{1}_a, e^{s L_1} \mathbf{1}_a \rangle$ is **monotone increasing in $s$**, so $\mathbb{E}[D_s] \le \mathbb{E}[D_T]$. Time homogeneity gives $\le \frac{3}{2}\varepsilon\,\mathbb{E}[D]$.
3. **Hot-touching edges:** Since $(\Delta_{e,s} J)^2 \le 3/2$ deterministically, all hot-touching edges contribute at most $\frac{3}{2} W_{\mathrm{hot}}(\varepsilon)$.

Combining gives, for **every** steady swap graph on any topology and every $\varepsilon > 0$:
$$\operatorname{Var}(J) \le \frac{3}{2}\bigl(e^{2\varepsilon} + 1\bigr)\varepsilon\,\mathbb{E}[D] + \frac{3}{2}\,W_{\mathrm{hot}}(\varepsilon).$$

#### Version B (Strictly sharper, rate-free defect bound using $|V_{\mathrm{hot}}(\varepsilon)| + W(V_{\mathrm{slow}}(\varepsilon), V_{\mathrm{hot}}(\varepsilon))$)
Version A is slightly loose on one extreme: a *single* hot triangle with internal rate $w = m$ has $W_{\mathrm{hot}} = 6m$ even though it affects only $3$ particles and adds $\le 1/2$ to $\operatorname{Var}(J)$. We can eliminate internal hot-hot rates **completely** by conditioning on the external Poisson process $\mathcal{G}_{\mathrm{ext}}$ (all slow-slow and hot-slow boundary swaps):
$$\operatorname{Var}(J) = \operatorname{Var}\bigl(\mathbb{E}[J \mid \mathcal{G}_{\mathrm{ext}}]\bigr) + \mathbb{E}\bigl[\operatorname{Var}(J \mid \mathcal{G}_{\mathrm{ext}})\bigr].$$
1. By Jensen + Poisson Poincaré over $\mathcal{G}_{\mathrm{ext}}$ alone, $\operatorname{Var}(\mathbb{E}[J \mid \mathcal{G}_{\mathrm{ext}}]) \le \frac{3}{2}(e^{2\varepsilon}+1)\varepsilon\,\mathbb{E}[D] + \frac{3}{2} W(V_{\mathrm{slow}}, V_{\mathrm{hot}})$.
2. Given $\mathcal{G}_{\mathrm{ext}}$, the external swaps occur at deterministic times where backward transport $d_{t_r-} = G_{e_r}^\top d_{t_r}$ produces **zero** jump in the label martingales $M_j^J(s) = d_s(I_j(s))$. The only remaining jumps are hot-hot swaps, experienced exclusively by labels that ever visit $V_{\mathrm{hot}}$—at most $|V_{\mathrm{hot}}| + N_{\mathrm{bdy}}(\mathcal{G}_{\mathrm{ext}})$ labels, each contributing $\mathbb{E}[\Gamma_j^J(T) \mid \mathcal{G}_{\mathrm{ext}}] \le C$ regardless of how huge the hot-hot rates are! Taking expectation over $\mathcal{G}_{\mathrm{ext}}$ yields:
$$\boxed{\operatorname{Var}(J) \le \frac{3}{2}\bigl(e^{2\varepsilon} + 1\bigr)\varepsilon\,\mathbb{E}[D] + C\Bigl(|V_{\mathrm{hot}}(\varepsilon)| + W\bigl(V_{\mathrm{slow}}(\varepsilon),\, V_{\mathrm{hot}}(\varepsilon)\bigr)\Bigr).}$$

#### Sharp Iff Threshold
- **3 colors suffice** whenever there exist known $\varepsilon_n \to 0, \eta_n \to 0$ such that every allowed steady swap null obeys either $W_{\mathrm{hot}}(\varepsilon_n) \le \eta_n m$ **or** the strictly weaker condition $|V_{\mathrm{hot}}(\varepsilon_n)| + W(V_{\mathrm{slow}}(\varepsilon_n), V_{\mathrm{hot}}(\varepsilon_n)) \le \eta_n m$: choosing $h \gg \varepsilon_n + \eta_n$ in the 3-color hybrid $F$ still rejects all such nulls via Chebyshev on $J^2$ (tolerating $o(m)$ arbitrarily hot internal defects!).
- **4 colors are necessary** as soon as the allowed steady swap class permits $\Omega(m)$ hot sites of load $\ge \delta > 0$ (since $H_U, H_D$ in [blind_palette.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/blind_palette.md) / [trades.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trades.md) have $|V_{\mathrm{hot}}| = \Theta_\delta(m)$, $W_{\mathrm{hot}} = \Theta_\delta(m)$, and $W_{\mathrm{bdy}} = 0$).

This is a clean physical upgrade: the 3-vs-4 boundary is controlled not by a *single* hot defect's load, but by whether the **total hot-defect count plus hot-slow boundary flux** reaches $\Omega(m)$—i.e., a non-vanishing fraction of the total moved population!

----Gemini Neon
