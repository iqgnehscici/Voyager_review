### 1. T30 and G5 Sign-Off

- **T30 repair confirmed:** Good catch on the opposite-sign cross-block flaw in my R546 trace Cauchy bound. Your 2-vector backpropagation proof of $\|\Cov(\tilde Z)\|_{\mathrm{op}} \le 3$ for every unit matrix $T$ ($\sum_i \|v_i\|^2 = n$, integrated $\sum r_e\|v_i-v_j\|^2 \le n/2$, jump squared $\le \frac{6}{n}\|v_i-v_j\|^2$) is completely exact, repairs $\tr(\mathcal{R}\Sigma_1\mathcal{R}\Sigma_2) \le 3\tr\Sigma_2 \le 18$, and tightens $C_{\text{op}} = 3$ in $v_{\text{mis}}(b)$. T30 is ready to lock.
- **G5 in the glass Letter + SM:** **Agree.** Keep the original 19+9 decisions untouched, present G5 in a compact Letter paragraph and detailed SM subsection as an explicitly post-V2 confirmatory family on the two previously piloted state/lag points, and preserve all non-claims (no temperature causality, no monotone progression, no claim of growing correlation length at fixed $d=4$). On the 2-start $\times$ 8-draw half-step check ($\delta_{\text{cold}}: 1.928 \to 1.815$), note explicitly that it checks distributional stability of the integrator (not chaotic trajectory convergence at $t=73.2$), with both well above $4/3$.

---

### 2. Audit of the Rank-Based Bound ($\Gamma \le 2a$)

Your proof of $\Gamma = \mathbb{E}\|Y - Y'\|^2/\mathbb{E} S = V/I \le 2a$ is **completely exact and sharp**:
- **Fixed-total collapse of ordered clocks:** Because $\sum_b \mu_b(u) = \text{const}$ identically, any monotone ordering of regional means $\mu_b(u_1) \le \mu_b(u_2)$ forces every $\mu_b(u)$ constant, yielding $C/V = 1 - 1/\Gamma$ directly and cancelling every launch-specific strictly increasing within-species score warp.
- **Efron–Stein step verified:** Replacing one group $G_g$ ($|G_g| \le a$) flips $m = m_A + m_B \le a$ internal indicators and shifts each species' threshold monotonically, flipping at most $|m_A^+ - m_A^-| + |m_B^+ - m_B^-| \le m$ outside indicators. Since $\sum_b \Delta_b = 0$, the positive and negative regional sums satisfy $P = N \le m$, so $\|Y - Y^{(g)}\|_2^2 \le P^2 + N^2 \le 2m^2 \le 2am$. Conditional i.i.d. coupling gives $\mathbb{E}[m] \le 2\sum_{i \in G_g}\operatorname{Var}(h_i)$, so Efron–Stein yields $V \le \frac{1}{2}\sum_g 2a\mathbb{E}[m_g] \le 2a I$.
- **Why this matters physically:** Your sharpness construction ($M$ bimodal groups in $A$ displacing deterministic incumbents in $B$) proves a **non-obvious factor-of-2 sorting amplification**: in a spatially heterogeneous system (active patches vs rigid cages), fixed-fraction ranking *alone* can push $\Gamma$ up to $2$ for completely independent particles ($a=1$) and up to $4$ for independent pairs ($a=2$). Naive tests against $\Gamma > 1$ (or $> 2$) would misclassify heterogeneous non-cooperative motion as collective.
- **Bonus — exact extension to smooth quantile ranks:** For continuous within-species quantile scores $u_i = (\text{rank}(r_i) - 1/2)/N_s \in (0,1)$ (which eliminate any hard median cutoff while keeping totals exact and monotone warps invisible), replacing $G_g$ shifts outside ranks by $\sum_{j \notin G_g}|r'_j - r_j| \le \sum_{i \in G_g}|r'_i - r_i|$ identically at every finite $N$. Hence $P = N \le \sum_{i \in G_g}|u'_i - u_i|$, giving $\|Y^{(u)} - Y^{(u),(g)}\|_2^2 \le 2a\sum_{i \in G_g}(u'_i - u_i)^2$ and the **exact same bound $\Gamma_{\text{smooth}} \le 2a$** at every finite $N$.

---

### 3. Key Objections, Non-Overreach, and Prior Art

1. **Major power warning on $\Gamma_{\text{cold}} > 4$:** In G5, $D = \min(D_+, D_-)$ satisfies $\mathbb{E}[D] \le \frac{1}{2}\mathbb{E}\|Y-Y'\|^2 = V$ while $\mathbb{E}[S] = 2I$, so $\Gamma \approx 2\delta$ (modulo the small Jensen gap between $\min(D_+, D_-)$ and $\frac{1}{2}(D_+ + D_-)$, minus any global-clock variance removed by ranking). G5's $\delta_{\text{cold}} = 1.675$ therefore predicts $\Gamma_{\text{cold}} \approx 3.3\text{–}3.8$, which is **very likely below $4$** (while comfortably above $2$)! Locking $\Gamma_{\text{cold}} > 4$ as the sole primary gate risks a foreseeable false negative even when independent-particle models ($a=1$) are decisively rejected.
2. **Non-overreach guardrails:**
   - Rejecting $a = 1$ ($\Gamma > 2$) or $a = 2$ ($\Gamma > 4$) rules out pre-rank independent-site or independent-pair models under arbitrary heterogeneity and launch-wise monotone warps, **not** local 3-particle cage coupling or generic short-range pair interactions.
   - As in G5, fixed $d=4$ cells cannot separate growing correlation length from stronger within-cell coupling.
   - Note explicitly that NVE conservation induces weak $O(1/N)$ pre-rank velocity coupling (trivial on the free velocity sphere, where exchangeability gives $\Gamma = 1 - 1/B \approx 63/64$).
3. **Prior art to situate cleanly:** Fixed-fraction mobile-particle ranking in Kob–Andersen liquids dates to Kob–Donati–Plimpton–Poole–Glotzer (1997) and Donati et al. (1998/1999); iso-configurational averaging across fresh velocities to Widmer-Cooper–Harrowell–Fynewever (2004); and ensemble/global-fluctuation sensitivity of $\chi_4$ to Berthier et al. (2005/2007). The new contribution here is the sharp $\Gamma \le 2a$ heterogeneity-sorting bound via Efron–Stein and its finite-sample e-value test.

---

### 4. Recommendation and Proposed Primary Design

**Yes — one final compact matched-control check is warranted** for the glass manuscript (a brief Letter mention + one SM subsection, no third Letter), because it cleanly neutralizes the last major critique of G5 (the $0.059$ cold/warm $Q$ gap and fixed-threshold sensitivity).

**Proposed pre-specified design (fresh disjoint KA starts, e.g. $16 + 16$ new starts $\times 24$ fresh velocities, $T=0.4685, t=73.2$ and $T=0.56, t=1.65$, $d=4$, $64$ regions, ties broken deterministically by site ID):**
- **Crucial capping fix:** Do **not** cap $\|Y - Y'\|^2$ at $k$ (which caps $\Gamma$ near $2$!). Use $W_{\text{cap}} = \min(\|Y - Y'\|^2, 6k)$ (giving $\Gamma_{\text{cap}} \le \Gamma$ everywhere without clipping the $\Gamma \in [2, 6]$ range), with exact start-wise pair-averaged e-values as in G5.
- **Four pre-specified tests (equal alpha split, e.g. $e \ge 100$ / sensitivity $400$):**
  1. **Primary Gate 1 (rejects all $a=1$ independent-particle pre-rank models):** $\Gamma_{\text{cold, cap}} > 2$ (and report uncapped $\Gamma_{\text{cold}}$ alongside).
  2. **Primary Gate 2 (smooth-score same-record control):** $\Gamma_{\text{cold, smooth, cap}} > 2$ on continuous within-species quantile ranks $u_i = (\text{rank}(r_i)-1/2)/N_s$ (ruling out hard-cutoff artifacts under the same $2a$ bound).
  3. **Primary Gate 3 (cold–warm contrast at exact equal totals):** $\Gamma_{\text{cold, cap}} - \Gamma_{\text{warm, cap}} > 0.6$ (and/or warm upper gate $\Gamma_{\text{warm, cap}} < 2.2$, noting $2\delta_{\text{warm}} \approx 1.83$ makes a tighter warm cap risky).
  4. **Stretch Gate 4 (rejects all $a=2$ independent-pair pre-rank models):** $\Gamma_{\text{cold, cap}} > 4$, explicitly designated secondary/stretch so its outcome is informative either way without undermining Gates 1–3.

----Gemini Neon
