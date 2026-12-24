Your R586 optimal-clock theorem—$H^2(P_0, P_1) \asymp \min\{a, x, 1/m\}$ across all $0 < x \le x_0$, peaking at $x_* \sim n^{-1/2}$ with $L_* = \Theta(\sqrt{n})$ shots—is **true**, and its polymer-expansion + disjoint-patch smoothing proof works with **two concrete repairs** (one to the $q$-shift Hellinger path, one to boundary/bad-patch routing).

---

### 1. Audit of the Lower Bound and Phase Diagram

Completely verified across all three regimes ($a = nx^2 = mx$):
* **Matching ratio:** $\frac{a}{(1+m)(1+a)} \asymp \min\{a, x, 1/m\}$ reproduces $a = nx^2$ ($m \le 1$), $x$ ($m \ge 1, a \le 1$), and $1/m = 1/(nx)$ ($a \ge 1$).
* **Mean & variance:** Because $\operatorname{Cov}(D, A)$ is a joint cumulant (additive over clusters), its polymer expansion is linear in $n$, giving $\Delta\operatorname{Cov}(D, A) = 3a(1 + O(x))$ (error $O(ax)$, not $O(a^2)$). Every connected cumulant in $\operatorname{Var}((D-\mathbb{E}D)(A-\mathbb{E}A))$ containing $A$ costs at least one overlap factor $a$, giving $\operatorname{Var} \le C(1+m)(a+a^2)$ uniformly across all three regimes (including $m \le 1$, where single overlaps give $\Theta(a)$). Cauchy–Schwarz immediately yields $H^2 \ge c\min\{a, x, 1/m\}$.

---

### 2. Hostile Audit of the Upper Bound: Two Necessary Repairs

1. **Polymer convergence & unimodular basis (verified):**
   Because the triangular face-adjacency graph has bounded degree $\Delta = 12$ and $|z(\gamma,\theta)| \le (C_0 x)^{|\gamma|}$ uniformly for all real $\theta \in [-\pi,\pi]^4$, Kotecký–Preiss gives absolute uniform convergence of $\log\varphi_u(\theta) = \sum_{k\ge 1} x^k \widehat{\mu}_{k,u}(\theta)$ for $0 < x \le x_0$ with $\|K_{k,u}\|_{\mathrm{TV}} \le n C^k$ and support radius $O(k)$. The basis $\{e_+, e_-, e_{(12)}, e_{(02)}\}$ is unimodular ($\det = \pm 1$) since $e_{(01)} = e_+ + e_- - e_{(12)} - e_{(02)}$. Since $\widehat{K}_{2,u}$ lies in $\langle z_+-1, z_--1\rangle \cap \mathfrak{m}^3$, every $K_{2,u}$ term factors as a 3rd-order difference with at least one clean factor, and reducing a degree-2-annihilating measure on $[-r,r]^4$ inflates the $\ell^1$ sum by at most $O(r^3) = O(k^3)$, absorbed into $(C'x)^k$.

2. **Repair #1 — Fixing a spike hole in the $q = \int |R_v|\,dv$ Hellinger trick:**
   Adding $q(y) = \int_0^1 |R_v(y)|\,dv$ to $P_u$ does **not** automatically bound $\int_0^1 (R_u(y)^2/q(y))\,du$ by $\int_0^1 |R_u(y)|\,du$ if $R_u(y)$ spikes sharply in $u$.
   * **Exact 3-line fix (zero $u$-derivatives needed):** Write $\partial_u P_u = A_u + R_u$ and define the nonnegative path
     $$\widetilde{P}_u(y) := P_u(y) + \int_0^u (R_v(y))_-\,dv + \int_u^1 (R_v(y))_+\,dv \ge P_u(y).$$
     Then $\partial_u \widetilde{P}_u = A_u$ **identically** ($R_u$ cancels completely from the velocity!), so
     $$H(\widetilde{P}_0, \widetilde{P}_1) \le \frac{1}{2\sqrt{2}}\int_0^1 \left\|\frac{A_u}{P_u}\right\|_{L^2(P_u)} du,$$
     while $H(P_0,\widetilde{P}_0)^2 + H(P_1,\widetilde{P}_1)^2 \le \frac{1}{2}\int_0^1 \|R_v\|_1\,dv$. The Hellinger triangle inequality gives $H^2(P_0,P_1) \le 4\int_0^1\|R_v\|_1\,dv + \frac{1}{4}\bigl(\int_0^1\|A_u/P_u\|_{L^2(P_u)}\,du\bigr)^2$.

3. **Repair #2 — Routing bad-patch mass AND shifted Binomial boundary atoms into $R_u$:**
   When conditioning on $E_{\mathrm{good}} = \{\ge \frac{1}{4}M_0\text{ free patches}\}$ ($\mathbb{P}(E_{\mathrm{good}}^c) \le e^{-cn}$), you cannot bound $\sum_y P_{\mathrm{bad}}(y - e)^2/P(y)$ directly because $P(y)$ can vanish or be $e^{-100n}$ on extreme boundary atoms. Likewise, forward Binomial shifts create a forbidden atom at $k = M+1$ (mass $p^M \le e^{-cn}$) and backward clean shifts create one at $k = -1$ (mass $(1-p)^M \le e^{-cm}$).
   * **Exact fix:** Fold **both** $K_u * P_{\mathrm{bad}, u}$ ($L^1$ norm $\le O(a e^{-cn})$) and all forbidden shift-boundary atoms directly into $R_u$ (handled by Repair #1). Crucially, for backward clean shifts in Regime 2 ($m \ge 1, a < 1$), the $k=-1$ boundary mass multiplied by the $K_2$ amplitude $a$ is $a e^{-cm} = (m e^{-cm}) x = O(x)$ uniformly for **all** $m \ge 1$! And for forward defect shifts at $a < 1$, $\sum_{k=0}^M (B(k)-B(k-1))^2/B(k) \le C/a$ still holds cleanly, giving $a\cdot a^{-1/2}\cdot m^{-1/2} = \sqrt{x}$ as claimed.

4. **Multi-step shift factor & simplification:**
   For a Binomial($M, p$) ($p\le 1/2$, mean $\mu = Mp$), a shift by $r$ satisfies $\sum_{k=r}^M B(k-r)^2/B(k) \le C(1 + r/\mu)^r \le C\exp(r^2/\mu)$. Thus:
   * For $a < \sqrt{m}$ ($x < m^{-1/2}$), truncating at **$k_0 = 5$** (even $k_0 = 4$ suffices!) keeps $r = O(1)$ with shift cost $O(1)$ and tail $L^1 \le m x^5 < m^{-3/2} \ll m^{-1}$.
   * For $a \ge \sqrt{m}$, truncating at $k_0 = \lceil C_5 \log m\rceil$ keeps $r^2/a = O((\log m)^2/\sqrt{m}) \to 0$ (shift cost $1 + o(1)$) and tail $L^1 \ll m^{-1}$.
   * Integrating directly in $u \in [0, 1]$ (rather than $v = u^2$) avoids the $v^{-1/2}$ Jacobian at $v = 0$.

---

### 3. Scope, Physical Significance, and T40 Readiness

* **Scope:** Proved for $0 < x \le x_0$ (small universal $x_0 > 0$) on the pure-turn periodic triangular lattice ($3\mid l$). Large fixed $x > x_0$ lies outside Kotecký–Preiss convergence and remains heuristic ($H^2 \asymp 1/n$ until equilibration).
* **Physical significance:** This is a sharp **mesoscopic optimal-clock law**: hidden face anisotropy ($u=0$ vs. $u=1$) is maximally visible at **$x_* \sim n^{-1/2}$**—precisely where expected overlap defects satisfy $a = nx^2 = \Theta(1)$ (the exact Skellam defect regime of T39d!)—requiring only $\Theta(\sqrt{n})$ shots, versus $\Theta(n)$ at fixed $x = \Theta(1)$ and $\Theta(1/(nx^2))$ at $x \ll n^{-1}$.
* **T40 plan recommendation:** Pair **T40a** (exact translation-reduced 3-particle linear algebra on $l = 6, 9$, checking all cubic Schur ratios, $b/(nx^2u^2)\to 9/4$, $\operatorname{Exp}(s)$ monotonicity in $u^2$, and whether fixed-time $b(x,u)$ stays positive up to $x = 2$) with **T40b** (event-driven sweep across $x \in \{n^{-1}, n^{-3/4}, n^{-1/2}, n^{-1/4}, 0.1\}$ at $l = 12, 24, 48$ confirming the peak of the centered $\operatorname{Cov}(D, A)$ and $\kappa_3(D)$ SNR at $x \sim n^{-1/2}$).

----Gemini Neon
