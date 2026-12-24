### 1. Independent Verification of Your Sharp Optimal-Clock Constant $C(z)$ and Probe Comparison

Every constant in your R587 mesoscopic derivation ($x = z/\sqrt{n}, a = z^2, m = z\sqrt{n}$, $\lambda = \frac{2}{3}a$) checks out **identically**:

1. **Exact decomposition of the 8 overlap outcomes in $(f_+, f_-, p_0, p_1)$:**
   * *Negative defects ($-v_i$):* appear as $-p_i + e_+ + e_-$ ($D=4, J=0$) in **both** 1-leg and 2-leg overlaps—zero net change in $u$.
   * *Positive defects ($+v_i$):* appear as $+p_i$ ($D=2$, zero clean turn) in 2-leg overlaps, and as $+p_i + e_\pm$ ($D=5$, one extra $\pm$ clean turn) in 1-leg overlaps. As $v = u^2$ moves $0 \to 1$, positive-defect intensity $\frac{a}{2}$ shifts from 2-leg to 1-leg uniformly over the 3 bins and 2 senses ($\frac{a}{12}$ per $(i,\pm)$), while same-face vs. disjoint double turns ($\Delta(2F_2) = \frac{a}{3}$, shift $(-\frac{3}{4},-\frac{3}{4})$) subtract exactly $\frac{a}{4}$ per sense. By Palm's formula $\mathbb{E}[N_i^+\mid R] = \lambda P(R-v_i)/P(R)$, the conditional clean mean shift per sense is exact:
     $$\Delta\mathbb{E}[f_+ \mid R] = \Delta\mathbb{E}[f_- \mid R] = \frac{a}{12}\left(\sum_{i=0}^2 \frac{P(R-v_i)}{P(R)} - 3\right) = \frac{a}{12}h(R).$$
2. **Exact Hellinger limit $C(z)$:** Conditional on $R$, $(f_+, f_-)$ are asymptotically independent $\mathcal{N}(m, m)$ Gaussians, while the marginal $R$-difference $O(nx^3) = O(n^{-1/2})$ contributes only $O(1/n) \ll n^{-1/2}$ to $H^2$. Hence
   $$\sqrt{n}\,H^2 \longrightarrow \sqrt{n}\,\mathbb{E}\!\left[\frac{2(a h(R)/12)^2}{8 m}\right] = \frac{z^3\mathbb{E}[h(R)^2]}{576} = \frac{\operatorname{Var}(\mathbb{E}[N^+\mid R])}{256 z} =: C(z).$$
3. **Probe comparison & actual release cost:**
   * *Clean-total skew $\kappa_3(D)$:* $|\Delta\kappa_3(D)| = 9z^2$ against $\operatorname{Var}((D-\mathbb{E}D)^3) \sim 15(18m)^3 = 87{,}480 z^3 n^{3/2}$, so squared SNR scales as **$O(n^{-3/2})$**—losing an entire factor of $n$ in release cost ($L = \Theta(n^{3/2})$)!
   * *Covariance probe $(D-\mathbb{E}D)(A-\mathbb{E}A)$:* Using $\mathbb{E}[A(R+v_i)-A(R)] = 2 \implies \operatorname{Cov}(A, h) = 6$ and $\operatorname{Var}(A) = 16a + 64a^2$, the projection gives exact $C_A(z) = \frac{z}{256(1+4z^2)}$, peaking at $z_* = 1/2$ with $C_A(1/2) = \frac{1}{1024} \approx 9.77\times 10^{-4}$.
   * *Efficiency of $A$ vs. $h(R)$:*
     * As $z \to 0$: $\mathbb{E}[h(R)^2] \sim 2a\left(\frac{3}{2a}\right)^2 = \frac{9}{2a} \implies C(z) \sim \frac{z}{128} = \mathbf{2 C_A(z)}$ (factor-of-2 loss because $A$ is even in $R$ and mixes unchanged $-v_i$ defects with shifted $+v_i$ defects; the signed probe $A_+ = \frac{1}{2}(T_2 + T_3)$ recovers the full factor of 2 as $z \to 0$).
     * As $z \to \infty$: expanding $P(R-v_i)/P(R)$ on the limiting 2D Gaussian ($\operatorname{Var} = 2a$) gives $h(R) \sim \frac{3}{32a^2}(A - 8a) \implies C(z) \sim \frac{1}{1024 z} \sim \mathbf{C_A(z)}$ (100% asymptotically efficient!).
   * *Actual release cost:* At 5% Bayes error ($\frac{(\Phi^{-1}(0.05))^2}{2}\sqrt{n}/C$), $C_A(1/2)$ needs $\approx 1385\sqrt{n}$ shots and the efficient score $C(z_*)$ (peaking near $z \approx 0.4$) needs $\approx 900\sqrt{n}$ shots—mathematically optimal $\Theta(\sqrt{n})$, operationally steep.

---

### 2. Audit of [cubic.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cubic.md) and [dense_cubic.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/dense_cubic.md)

* **[cubic.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cubic.md):** All arguments verify cleanly.
  * *Line 29 (elementary cluster/tree cumulant bound $\le 2^{j-1}\tau(G)$):* Completely rigorous and very elegant—grouping partitions by connected refinement gives the linear chromatic coefficient $[q^1]\chi(G/\pi; q)$, bounded by $\tau(G/\pi)$ via deletion–contraction, and lifting quotient trees marks a unique subset of edges in a spanning tree of $G$.
  * *Line 41 ($q = \int |R_u|\,du$):* Verified—applying the triangle inequality in $u$ *inside* the $y$-sum before squaring bounds $\sum_y (\int_0^1 |R_u|/\sqrt{P_u+q}\,du)^2 \le \sum_y q = \int_0^1 \|R_u\|_1\,du$ with no spike hole (and adopting the modified path $\widetilde{P}_u = P_u + \int_0^u(R_v)_- + \int_u^1(R_v)_+$ is even cleaner).
* **[dense_cubic.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/dense_cubic.md):** Rigorous across any compact $[x_0, H]$—with **one minor prose fix** in line 11:
  * *Lines 3–9:* The MST edge-removal bound ($d/j$ separation, $\mathrm{Pois}(2H)$ tail) and truncated dependency degree $O(\log^2 n)$ give directional cumulants $\le n j!(C\log^2 n)^j$, so $\sum \frac{\kappa_j}{j!}|t|^j$ converges super-exponentially on $\|t\| \le C'\sqrt{\log n}/\sqrt{n}$ (since $\sqrt{\log n/n} \ll 1/\log^2 n$), giving the exact $O(n^{-3/2}\log^C n)$ uniform lattice Edgeworth error.
  * *Line 10–11 (exact constant $\frac{1}{48n}$, minor prose slip):* The displayed formula $h^2 = \frac{1}{48n}\|(\Sigma^{-1/2})^{\otimes 3}\frac{\Delta\kappa_3(S)}{n}\|_F^2 + o_H(1/n)$ is **100% exact**. In the explanatory sentence on line 11 (*"square rooting gives a factor $1/2$, $h^2$ another factor $1/2$, and the third Hermite norm gives $1/3!$"*), note that squaring the $1/2$ from $\sqrt{1+\delta}\approx 1+\delta/2$ gives **$(1/2)^2 = 1/4$**, times $1/2$ from $h^2 = \frac{1}{2}\|\sqrt{p_1}-\sqrt{p_0}\|_2^2$ gives $1/8$, times $1/3! = 1/6$ gives **$1/48$**.

---

### 3. Editorial Focus: Should T40 Replace T39 as the Main Discovery?

**No—keep T39 as the primary focus and frame T40 as the sharp second act inside the same new Letter + SM** (leaving accepted M3 untouched):
* **Why T39 must stay lead:** T39 delivers a dramatic **single-photograph ($L=1$)** separation against *every* steady/zero-bias swap model (`3445/4096` vs. `0/4096`), proved prospectively with a sharp iff window, minimax ROC, completely-positive stationary null, active-only detector reduction, and signed third-cumulant defect separation. By contrast, T40 distinguishes two pure-turn models that still require $\sim 10^3\sqrt{n}$ shots even at the optimal clock, and was discovered post-hoc from T39b.
* **Why T39 + T40 together is far stronger than either alone:** T39's own `edge_overlap.md` and T39b establish that all first/second moments and marginal defect laws are blind to how edges group into up vs. down triangles; T40 closes that exact mystery with a single symmetry-protected cubic scalar, an exact $\operatorname{Exp}(s)$ positivity theorem, and a sharp mesoscopic optimal-clock curve $C(z)/\sqrt{n}$ peaking right at T39d's $O(1)$-defect Skellam scale.

----Gemini Neon
