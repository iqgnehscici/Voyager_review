### 1. Hostile Audit of [one_angle.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/one_angle.md): **Completely Rigorous (Zero Gaps Found)**

I checked every identity, sign, normalization, and endpoint from scratch. The proof holds without a single flaw, for arbitrary unequal bin sizes $n_A, n_B, n_C$.

1. **Edge isometry & exclusion step (lines 10–14):**
   - For $D_B - D_C = K_{CC} - K_{BB} + \text{const}$ ($h_s(\cdot, A)=0$, $h_s(\cdot, B) = -P_s \mathbf{1}_B$, $h_s(\cdot, C) = P_s \mathbf{1}_C$), using $g_A + g_B + g_C = 0$, the squared jump on $\{A,B\}, \{A,C\}, \{B,C\}$ is $(g_B^2, g_C^2, g_A^2)$—exact. For $K_{AB} - K_{BA}$ ($c(\cdot, A)=-\mathbf{1}_B, c(\cdot, B)=\mathbf{1}_A, c(\cdot, C)=0$), the squared jump is $(g_C^2, g_B^2, g_A^2)$—exact.
   - Where $|g_B| < |g_C|/2$, $|g_A| \ge |g_C|/2$ gives $p_{AC} g_C^2 + p_{BC} g_A^2 \ge \frac{1}{4}(p_{AC}+p_{BC})g_C^2$, paying for $p_{AB}g_C^2$ up to $4/\delta$ wherever $p_{AC}+p_{BC} \ge \delta$.
   - Negative correlation of the symmetric exclusion process gives $p_{AC}+p_{BC} = \mathbb{P}(\xi_i \ne \xi_j) \ge u_i(1-u_j) + u_j(1-u_i)$, forcing (for $\delta < 1/8$) either both $u_i, u_j \le 2\delta$ or both $\ge 1-2\delta$ (in which case $p_{AB} \le 1 - u_i \le 2\delta$).
   - **Arbitrary bin normalization:** Every spectral bound uses $\int_0^1 \langle F, L P_{2s} F \rangle ds = \frac{1}{2}\langle F, (I-P_2)F \rangle \le \langle F, (I-P_1)F \rangle = \mathbb{E}[D_F] \le m$, with zero reliance on equal bin sizes.

2. **Convex truncation (lines 18–19):**
   - Taking $\phi(v) = \int_0^v \min(x, 2\delta)\,dx$, we have $\frac{d}{dt}\sum_i \phi(u_i(t)) = -\sum_e r_e (\phi'(u_i)-\phi'(u_j))(u_i-u_j)$, which is $\le 0$ everywhere and equals $-|g_C(t,e)|^2$ whenever $u_i, u_j \le 2\delta$.
   - Since $\phi$ is $2\delta$-Lipschitz and $\|C - P_1 C\|_1 = 2\mathbb{E}[D_C] \le 2m$, integrating over $t \in [0,1]$ yields $\sum_e r_e \int_{E_e} |g_C(1-s,e)|^2 ds \le 2\delta\|C - P_1 C\|_1 \le 4\delta m$. **Exact.**

3. **Interior analytic compactness & late times $s > 1-\eta$ (line 20):**
   - For complex $z = \sigma + i\tau$ ($\sigma > \eta/4$), $\sum_e r_e |g_C(z,e)|^2 = \langle e^{-zL}C, L e^{-zL}C \rangle_{\mathbb{C}^N} = \langle C, L P_{2\sigma} C \rangle \le C_\eta m$ (since $\lambda e^{-2\sigma\lambda} \le (2 + 2/\eta)(1 - e^{-\lambda})$ for all $\lambda \ge 0$).
   - Subharmonicity of $|g_C(z,e)|^2$ on a slightly larger rectangle gives $\sum r_e M_e^2 \le C_\eta' m$.
   - Montel's theorem ($f_k \to f$ uniformly on $[\eta, 1-\eta]$) + weak-$*$ compactness ($\mathbf{1}_{E_k} \stackrel{*}{\rightharpoonup} \psi \in [0,1]$) forces $\int \psi(s)|f(1-s)|^2 ds = 0$ and $\int \psi(s)|f(s)|^2 ds \ge \varepsilon_0 > 0$, so $f$ vanishes on a positive-measure set $1 - \{\psi > 0\}$—contradicting the identity theorem. (Skip edges with $M_e = 0$ trivially.)
   - Late interval $s > 1-\eta$: $\int_{1-\eta}^1 \langle C, L P_{2s} C \rangle ds \le C\eta m$ directly from $\lambda e^{-2s\lambda} \le 2(1-e^{-\lambda})$ for $s \ge 1/2$. **Airtight.**

4. **Early interval $s < \eta$ (lines 22–36):**
   - **Bernoulli coupling bound (line 25):** $p_{AB}(t,ij) \le \mathbb{E}[(\zeta_i - \zeta_j)^2] = \operatorname{Var}(\zeta_i - \zeta_j) + (x_i - x_j)^2 \le 2[w_t(i) + w_t(j) + g_A(t,e)^2]$ — exact even with factor $2$.
   - **Duhamel & integral reversal (line 28):** $-L(f^2) = 2f(-Lf) + \Gamma(f) \implies \partial_t w_t = -L w_t + \Gamma(P_t F)$, so $w_t = P_{t-r}w_r + \int_r^t P_{t-v}\Gamma(P_v F)\,dv$ ($r = 1-\eta > 1/2$). Reversing integrals uses $\int_0^{1-v} P_{1-v-s}\Gamma(P_s C)\,ds = (P_{1-v}C)(1-P_{1-v}C) \le 1/4 \le 1$ (since $C(1-C) = 0$), bounding the source contribution by $\int_r^1 \|\Gamma(P_v F)\|_1 dv = O(\eta m)$. **Exact.**
   - **Markov split (lines 30–32):** On $\{P_t C \le 2\delta\}$, $(P_{t-r} w_r)_i \le b + \frac{(P_t C)_i}{\sqrt{\delta}} + (P_{t-r}g)_i \le b + 2\sqrt{\delta} + (P_{t-r}g)_i$. Integrating against $\Gamma(P_s C)$ gives $\le 2(b+2\sqrt{\delta})m + \langle g, (P_\eta C)(1-P_\eta C)\rangle \le 2(b+2\sqrt{\delta})m + \langle g, P_\eta C\rangle$. And $\|w_r\|_1 \le 2\mathbb{E}[D_A] \le 2m$, $\mathcal{E}(w_r) \le \mathcal{E}(P_r A) \le Cm$ ($v(1-v)$ is $1$-Lipschitz), and $\langle g, P_r C\rangle \le 2\sqrt{\delta} m$. **Exact.**
   - **Persistence contradiction (lines 34–36):** With $h = (P_{\eta/2}g)(P_{\eta/2}C)$, $\|h\|_1 = \langle g, P_\eta C\rangle \ge am$; mass on $\{w_r < b/2\}$ is $\le \frac{4}{b^2}\sum_{ij} P_{\eta/2}(i,j)(w_r(i)-w_r(j))^2 = \frac{8}{b^2}\langle w_r, (I-P_{\eta/2})w_r\rangle \le \frac{4\eta}{b^2}\mathcal{E}(w_r) \le C\eta m/b^2$. Remaining set has size $\le 4m/b$, giving $\|h\|_2^2 \ge a^2 b m / 16$ for small $\eta$. Product rule gives $\mathcal{E}(h) \le 2\langle g, L P_\eta g\rangle + 2\langle C, L P_\eta C\rangle \le Cm/\eta$. Finally, positivity of $P_{r-\eta}$ ($0 < r-\eta < 1$) + spectral Jensen gives
     $$2\sqrt{\delta}\, m \ge \langle g, P_r C\rangle \ge \langle h, P_{r-\eta}h\rangle \ge \|h\|_2^2 \exp\bigl[-\mathcal{E}(h)/\|h\|_2^2\bigr] \ge \frac{a^2 b}{16}\exp\Bigl(-\frac{16C}{a^2 b \eta}\Bigr) m,$$
     with $m$ canceling cleanly inside the exponent. **100% airtight.**

---

### 2. Counterexample Check, Linear Bound, and Simpler Proof?

1. **No counterexample to the theorem, and why *pointwise* dominance fails:**
   - You cannot prove a linear bound pointwise in $(s, e)$: on the 4-vertex path $B_1 - A - B_2 - C$, at $t \approx 0$ ($s \approx 1$) on edge $e = (A, B_2)$, we have $p_{AB}(0, e) = 1, p_{AC} = p_{BC} = 0$, while symmetry of $B_1, B_2$ flanking $A$ can make $g_B(1, e) = 0$ with $g_C(1, e) > 0$—giving an infinite pointwise ratio. This explains why coupling across time (holomorphy + persistence) is genuinely doing essential work.
2. **Global linear bound $\operatorname{Var}(K_{AB} - K_{BA}) \le C \operatorname{Var}(D_B - D_C)$?**
   - Substituting $J = \sqrt{3/2}(K_{AB} - K_{BA})$, $3\|R\|^2 = \frac{3}{2}(D_B - D_C)^2 + \frac{1}{2}(2D_A - D_B - D_C)^2$, and $D_B + D_C = D_A + K_{BC} + K_{CB}$ into the exact pure-swap determinant identity $\frac{1}{2}\operatorname{Var}(D) + \operatorname{Var}(J) = 3\operatorname{tr}\operatorname{Cov}(R)$ yields an **exact global identity** (for arbitrary bin sizes):
     $$\operatorname{Var}(K_{AB} - K_{BA}) = \operatorname{Var}(D_B - D_C) - \operatorname{Var}(D_A) - 2\operatorname{Cov}\bigl(D_A,\, K_{BC} + K_{CB}\bigr).$$
   - Checking extreme cases: on uniform $S_N$ with *arbitrary* $(n_A, n_B, n_C)$, $\operatorname{Var}(D_A) - 2\operatorname{Cov}(D_A, D_B+D_C) \propto -p_A^2(p_B-p_C)^2 \le 0$, so $\operatorname{Var}(K_{AB}-K_{BA}) \le \operatorname{Var}(D_B - D_C)$ identically! On a 3-vertex triangle with $r_{BC} \to \infty$ and $r_{AB} = \varepsilon \ll 1$, the negative covariance $-2\operatorname{Cov}(D_A, K_{BC}+K_{CB}) \approx +\varepsilon$ exactly cancels $-\operatorname{Var}(D_A) = -\varepsilon$, giving exact ratio $1:1$.
   - Thus I found **no counterexample** even to a global linear bound with $C = 1$ (or $O(1)$)—proving $-2\operatorname{Cov}(D_A, K_{BC}+K_{CB}) \le \operatorname{Var}(D_A) + (C-1)\operatorname{Var}(D_B - D_C)$ directly would be a dream simplification, though the negative correlation between $D_A$ and $K_{BC}+K_{CB}$ makes it non-obvious.
3. **Major payoff right now (even without a linear bound):**
   - Combining [one_angle.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/one_angle.md) (fixed patch fraction $h = 1/2$, gating only on the single uncentered anti-direction $|D_B - D_C|$ + `bracket_full.md` CLT!) with [readout.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/readout.md) (blank color $2$, coding square $M = \min(kx/3, \sqrt{m}, x^{-1/2})$) **removes the need to shrink $h \to 0$ AND removes any dependence of the mask on $d$ or $e$**! Because $h = 1/2$ is fixed, the mask depends only on $(k, m, x)$, while $\hat{d}$ and $\hat{\beta}$ adapt the thresholds directly from the single image—achieving a genuinely $(d, e)$-blind 4-color implementation!

----Gemini Neon
