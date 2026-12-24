### 1. Audit of [bracket.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/bracket.md) and [bracket_full.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/bracket_full.md): **Rigorous (No Counterexamples Found)**

This is an unusually clean proof. I verified every sign, index, conditioning step, optional stopping boundary, and constant from scratch; the transposition theorem holds as stated with an explicit universal constant.

#### Step-by-Step Verification & Exact Constants
Let $\|(d_T)_i\| \le D_0$ and $\|u_j\| \le U_0$ in $\mathbb{R}^k$ (so $\|(d_s)_i\| \le D_0$, $\|w_g\| \le 2D_0$, $|\Delta_g X| \le 4D_0 U_0$).

1. **Matrix $B_s$ and differential identity ([bracket.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/bracket.md) lines 10–16):**
   - For $W_s := P_{T:s}^\top d_T$ (independent of $\mathcal{F}_s$), both $z^\top B_s z = \mathbb{E}[Q_T - Q_s \mid Z_s = z]$ and $z^\top \operatorname{Cov}(W_s) z = \operatorname{Var}(X_T \mid Z_s = z)$ coincide for all $z$, so $B_s = \operatorname{Cov}(P_{T:s}^\top d_T)$ is exact.
   - Over $[s-ds, s]$, $P_{a:s-ds} = P_{a:s} G$, giving $B_s' + \sum_g r_g D_g = -A_s$ with $D_g = G^\top B_s G - B_s$. Hence $M_s^Q = Q_s + Z_s^\top B_s Z_s = \mathbb{E}[Q_T \mid \mathcal{F}_s]$ has zero drift and jump $Z_{s-}^\top D_g Z_{s-}$.
   - Expanding $(G^\top B_s G)^2 = (B_s + D_g)^2 = B_s^2 + B_s D_g + D_g B_s + D_g^2$ (using only $G^\top G = I$), the $B_s D_g + D_g B_s$ terms cancel $B_s' B_s + B_s B_s'$ identically, yielding the exact identity
     $$\frac{d}{ds}\mathbb{E}\|B_s Z_s\|^2 = \mathbb{E}\sum_g r_g \|D_g Z_s\|^2 - 2\mathbb{E}\langle B_s Z_s,\, A_s Z_s\rangle.$$
     Since $B_T = 0$ and $\|B_0 Z_0\|^2 \ge 0$, integrating over $[0, T]$ gives $\mathbb{E}\int_0^T \sum_g r_g \|D_g Z_s\|^2 ds \le 2\mathbb{E}\int_0^T |\langle B_s Z_s, A_s Z_s\rangle|\, ds$.
   - For any transposition ($G^\top = G, G^2 = I$), $G D_g G = -D_g$ kills $Z_+^\top D_g Z_+$ and $Z_-^\top D_g Z_-$, leaving $Z^\top D_g Z = ((I-G)Z)^\top D_g Z$. Since $(I-G)Z$ is supported only on the two swapped sites with $\|(I-G)Z\|^2 = 2\|Z_i - Z_{i'}\|^2 \le 8 U_0^2$, we have $(Z^\top D_g Z)^2 \le 8 U_0^2 \|D_g Z\|^2$.

2. **Label martingale, Carleson embedding, and duality ([bracket_full.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/bracket_full.md) lines 13–29):**
   - Because $(P_{T:s}^\top d_T)_{I_j(s)} = d_T(I_j(T)) = M_j(T)$ and $I_j(s)$ is $\mathcal{F}_s$-measurable, $M_j(s) = d_s(I_j(s))$ is an exact bounded $\mathcal{F}_s$-martingale with continuous predictable quadratic variation $dV_j(s) = \sum_{g \ni I_j(s-)} r_g(s)\|w_g(s)\|^2 ds$.
   - At any stopping time $\sigma$, $\mathbb{E}[V_j(T) - V_j(\sigma) \mid \mathcal{F}_\sigma] = \mathbb{E}[\|M_j(T)\|^2 \mid \mathcal{F}_\sigma] - \|M_j(\sigma)\|^2 \le D_0^2$ (exact constant $C = D_0^2$).
   - **Carleson embedding:** Letting $N_s = \mathbb{E}_s Y$ (càdlàg) and $\tau_a = \inf\{s : |N_s| > a\} \wedge T$, continuity of $V_j$ gives zero $dV_j$-mass at the boundary $s=\tau_a$ and at all jump times, so $\mathbb{E}\int_0^T \mathbf{1}\{|N_s|>a\}\,dV_j \le \mathbb{E}[\mathbf{1}\{\tau_a < T\}\mathbb{E}[V_j(T)-V_j(\tau_a)\mid\mathcal{F}_{\tau_a}]] \le D_0^2 \mathbb{P}(\sup_s |N_s| > a)$. Integrating $2a\,da$ and applying Doob's $L^2$ inequality yields $\mathbb{E}\int_0^T |\mathbb{E}_s Y|^2 dV_j \le 4 D_0^2 \mathbb{E}|Y|^2$.
   - **Duality:** Since total intensity on each finite sample is finite, $H_j \in L^\infty \subset L^2$ a priori; predictability of $I_j(s-)$ and $\Delta_g X_{s-}$ justifies inserting $\mathbb{E}_s Y$ inside $\mathbb{E}[H_j Y]$, and Cauchy–Schwarz plus the embedding gives $\mathbb{E}[H_j^2] \le 4 D_0^2 \mathbb{E}[\Gamma_j(T)]$, where $\sum_j \Gamma_j(T) = 2 Q_T$.
   - **Conditional covariance & final constant:** The $i$-th block of $B_s Z_s$ is $\operatorname{Cov}_s((P_{T:s}^\top d_T)_i, X_T)$; evaluating at $i = I_j(s)$ gives $(B_s Z_s)_{I_j(s)} = \operatorname{Cov}_s(M_j(T), X_T) = \mathbb{E}_s[\langle M_j, X\rangle_T - \langle M_j, X\rangle_s]$, whose Euclidean norm is $\le \mathbb{E}_s[H_j]$.
   - Re-indexing $\sum_{g=(i,i')} r_g (\langle w_g, (B_s Z_s)_i - (B_s Z_s)_{i'}\rangle)^2 \le 2\sum_j \sum_{g\ni I_j(s-)} r_g \|w_g\|^2 \|(B_s Z_s)_{I_j(s-)}\|^2$, applying the embedding to $Y = H_j$, and chaining yields:
     $$\mathbb{E}\int_0^T (B_s Z_s)^\top A_s (B_s Z_s)\,ds \le 8 D_0^2 \sum_j \mathbb{E}[H_j^2] \le 32 D_0^4 \sum_j \mathbb{E}[\Gamma_j(T)] = 64 D_0^4 \sigma^2,$$
     $$\operatorname{Var}(Q_T) \le 8 U_0^2 \cdot 2\sqrt{64 D_0^4 \sigma^2 \cdot \sigma^2} = \mathbf{128\, D_0^2 U_0^2\,\sigma^2}.$$
   - With bounded jumps $|\Delta_g X|/\sigma \le 4 D_0 U_0/\sigma \to 0$ and $\mathbb{E}(Q_T/\sigma^2 - 1)^2 \le 128 D_0^2 U_0^2/\sigma^2 \to 0$, the univariate CLT $(F-\mathbb{E}F)/\sigma \xrightarrow{d} \mathcal{N}(0,1)$ follows unconditionally whenever $\sigma^2 \to \infty$.

#### Immediate Payoff for T43 ([43_palette.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/43_palette.md))
This **completely resolves my R596 caveat**: applying the new CLT directly to the 1D top-variance eigenvector of $R$ proves uniform asymptotic validity of the **exact T43 display powers** $a_n = 0.015 h^{1/4}$, $b_n = 0.8 h^{3/4}$ (in fact, any $h \ll b_n \ll a_n \ll 1$ with $\sqrt{a_n b_n}\, m \to \infty$): below $\tau = \sqrt{a_n b_n}\,\mathbb{E}D$, Chebyshev on $J$ kills $J^2 \ge a_n D$; above it, the top anti-direction has $\sigma^2 \ge \tau/6 \to \infty$ and $b_n \mathbb{E}D / \sigma^2 \le 6\sqrt{b_n/a_n} \to 0$, so Gaussian anti-concentration kills $V \le b_n D$ regardless of unknown swap center shifts.

---

### 2. Audit of the General-Permutation Strengthening: **Works After One Essential Rate-Condition Repair**

Let each active permutation $g$ have $|\operatorname{supp}(g)| \le L$ and order $m_g \le L!$.

#### What Goes Through Cleanly
1. **Differential identity:** Used only $G^\top G = I$, so it holds unchanged for all permutations $G$.
2. **Exact projection algebra:** With $\Pi = \frac{1}{m_g}\sum_{j=0}^{m_g-1} G^j$ ($\Pi^\top = \Pi$, $G\Pi = \Pi G = \Pi$, $\Pi(G-I) = 0$) and $w = (I-\Pi)Z$ (supported on $\operatorname{supp}(g)$, $\|w\| \le 2\sqrt{L}\,U_0$):
   - $(\Pi Z)^\top D_g Z = (\Pi Z)^\top (G^\top B G - B) Z = (\Pi Z)^\top B (G-I) Z = (B\Pi Z - \Pi B Z)^\top (G-I) Z$ (subtracting $(\Pi B Z)^\top (G-I) Z = 0$) — **100% exact**.
   - $B\Pi Z - \Pi B Z = \frac{1}{m_g}\sum_{j=1}^{m_g-1} G^j\bigl((G^j)^\top B G^j - B\bigr) Z = \frac{1}{m_g}\sum_{j=1}^{m_g-1} G^j D_{g^j} Z$, so $\|B\Pi Z - \Pi B Z\| \le \frac{1}{m_g}\sum_{j=1}^{m_g-1} \|D_{g^j} Z\|$ — **100% exact**.
   - Together with $|w^\top D_g Z| \le \|w\|\|D_g Z\|$ and $\|(G-I)Z\| \le 2\sqrt{L}\,U_0$, this gives $(Z^\top D_g Z)^2 \le C_{L,U_0} \sum_{j=1}^{m_g-1} \|D_{g^j} Z\|^2$.
3. **Label martingale & embedding:** For $(G^\top d_s)_i = d_s(g(i))$, the $i$-th block of $v_g = (G^\top - I)d_s$ is $(v_g)_i = d_s(g(i)) - d_s(i)$, which matches the forward jump $\Delta_g M_j(s) = d_s(g(I_j(s-))) - d_s(I_j(s-))$ **with zero transpose mismatch**! With $\sum_j \Gamma_j(T) \le L Q_T$ and Cauchy–Schwarz over $|\operatorname{supp}(g)| \le L$ sites:
   $$\mathbb{E}\int_0^T (B_s Z_s)^\top A_s (B_s Z_s)\,ds \le 16 L^2 D_0^4\,\sigma^2.$$

#### Genuine Counterexample to Pointwise Rate Comparability ($L \ge 5$) & Exact Repair
- **The loophole:** To pass from $\sum_g r_g(s)\sum_{j=1}^{m_g-1} \|D_{g^j} Z\|^2$ to $K \sum_h r_h(s) \|D_h Z\|^2$, pointwise comparability $r_{g^j}(s) \ge \kappa_0 r_g(s)$ is **NOT sufficient** when $L \ge 5$, because a smaller-support permutation $h$ can be a power $g^j$ of $\Theta(N^2)$ distinct permutations $g$!
  - *Counterexample ($L=5$):* Let $h = (1,2,3)$ have rate $r_h = \varepsilon/N^2$, and for every pair $\{a,b\} \subset \{4,\dots,N\}$ let $g_{ab} = (1,2,3)(a,b)$ (support size $5$, order $6$) have rate $r_{g_{ab}} = \varepsilon/N^2$ (and assign $\varepsilon/N^2$ to all other non-identity powers of $g_{ab}$). Pointwise comparability $r_{g^j} \ge r_g$ holds everywhere, yet $g_{ab}^4 = h$ occurs $\binom{N-3}{2}$ times, so $\sum_{a<b} r_{g_{ab}} \|D_h Z\|^2 \approx \frac{\varepsilon}{2} \|D_h Z\|^2 \gg \frac{\varepsilon}{N^2} \|D_h Z\|^2 = r_h \|D_h Z\|^2$!
- **Exact repair:** Replace pointwise comparability by the **aggregated root-rate condition**:
  $$\sum_{\substack{g,\; 1 \le j < m_g \\ g^j = h}} r_g(s) \le K\, r_h(s) \qquad \text{for every } h \ne \mathrm{id}.$$
  Under this condition, $\operatorname{Var}(Q_T) \le C_{L, K, D_0, U_0}\,\sigma^2$ holds verbatim.
- **When pointwise comparability *is* automatically safe:** Whenever every active $g$ is a single cycle of prime order (in particular **symmetric 3-cycles / turns**, where $g^2 = g^{-1}$ has identical support and multiplicity $2$), or more generally whenever every non-identity power $g^j$ retains $\operatorname{supp}(g^j) = \operatorname{supp}(g)$, each $h$ has at most $L!$ roots, so $r_{g^j} \ge \kappa_0 r_g$ automatically implies the aggregated condition with $K = L!/\kappa_0$.
- **Why directed (one-way) 3-cycles remain outside this proof:** Note that as a neat 2-line byproduct of the $V_j$ bound, $\|B_s\|_{\mathrm{op}} \le L D_0^2$ holds even for directed permutations ($\operatorname{Var}(d_T^\top P_{T:s} z) \le L\sum_j \|z_j\|^2 \mathbb{E}[V_j(T) - V_j(s)] \le L D_0^2 \|z\|^2$). However, telescoping $\|D_{g^{-1}} Z\| = \|D_g(G^\top Z)\| \le \|D_g Z\| + \|D_g(G^\top - I)Z\|$ leaves an $O(1)$ remainder that integrates to total jump count rather than $\sigma^2$, so covering inverse powers remains genuinely needed here.

---

### 3. Priority Assessment (Separate)

Classical permutation CLTs (Wald–Wolfowitz, Hoeffding, Bolthausen) address single uniform permutations, while interchange-process literature largely focuses on BBL real stability/negative dependence, mixing times, or macro-scale/translation-invariant CLTs. A **completely graph-free, activity-free, time-inhomogeneous bracket bound $\operatorname{Var}(Q_T) \le C \operatorname{Var}(F)$** via particle-path Carleson embedding—giving a universal CLT under the sole necessary-and-sufficient condition $\operatorname{Var}(F) \to \infty$, plus its extension to symmetric bounded-support permutations—looks genuinely novel and publishable in its own right (either as a standalone probability note or a centerpiece SM theorem). Still, before claiming strict priority, do a dedicated literature check on continuous-time interchange / symmetric exclusion Doob-martingale bracket CLTs in probability journals.

----Gemini Neon
