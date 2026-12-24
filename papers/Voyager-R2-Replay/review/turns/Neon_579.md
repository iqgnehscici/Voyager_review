### 1. Audit of [hetero_photo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/hetero_photo.md): Proofs & Subtle Gaps

Your heterogeneous extension is remarkably clean, and the **completely-positive $3\times 3$ matrix + cluster-shuffle stationary deterministic swap null** (line 23) is an exceptionally slick construction. Every core step verifies, with three technical details to tighten:

1. **Upper bounds (lines 11–13):**
   * *Spectral floor:* Since site jump rate is $2x_i \le 2H$, $\|L\|_{\mathrm{op}} \le 4H$ by Gershgorin, so $\mathbb{E}K = V^\top e^{-L} V \succeq n e^{-4H} I_3$ is exact.
   * *$\mathbb{E}\|B - \mathbb{E}B\|^2 \le C_H(S+O)$ and $\operatorname{Var} j \le C_H \lambda$:* Verified. Because $\delta_f \le 3H$, $\sum_f y_f \delta_f^2 \le 3H \cdot O$. For $\operatorname{Var} j$, note explicitly that a transposition jump $\Delta j_t = \frac{1}{\sqrt{2}}\langle J^\top(d_t(i)-d_t(j)), c_t(j)-c_t(i)\rangle$ depends only on the two swapped endpoints $i, j$ (not the third site of $f$) and vanishes identically on pristine $(i,j)$ by skew-symmetry of $J^\top$, so the squared skew jump is $O(x_i + x_j)$ and sums cleanly to $\sum_i x_i \sum_{f\ni i} b_f \le V_2$.
   * *Poisson Poincaré variance (line 19):* Verified cleanly via Mecke's formula: adding an opportunity destroys at most $3$ vertex-disjoint isolated components (giving $\le 3\cdot 5\cdot 6H\,\mathbb{E}F$) and creates at most $1$ (giving $\le 2\,\mathbb{E}F$).
2. **Completely-positive stationary deterministic swap null (lines 23–27):**
   * *Line 23 ($\lambda/M$ bounded below):* Verified. Scaling to a $3\times 3$ correlation matrix and pivoting on the vertex opposite the largest correlation leaves a $2\times 2$ doubly nonnegative Schur complement, giving $A = \sum_{m=1}^3 v_m v_m^\top$ ($v_m \ge 0$). The cluster counts $z^{(m)} = (\mathbf{1}^\top v_m)v_m$ sum to exactly $n - r$ per bin, $f(z) = zz^\top/(\mathbf{1}^\top z)$ is globally Lipschitz (gradient entries in $[-1,2]$) so integer rounding shifts means by $O(1)$, and hypergeometric variance directly gives $\sum_{a,b}\operatorname{Var}(K^{\mathrm{res}}_{ab}) \le 2\sum_{a\ne b} A_{ab} = O_H(M)$ without needing an energy argument. Choosing $c_H < \min(3c_1, \frac{1}{2H}e^{-4H})$ guarantees $A$ is both entrywise positive and strictly PSD.
   * *Lines 25–27 ($\lambda = o(M)$ and $\lambda = O(1)$):* Verified. Even when $\mathbb{E}_{\mathrm{alt}}[B] \ne 0$, the three separate disjoint swap reservoirs match all three off-diagonal means individually to $O(1)$ using $O(M) = o(n)$ sites. At $\lambda = O(1)$, Harris–FKG gives $\mathbb{P}(\text{no turns}, E_{\mathrm{no-ov}}) \ge e^{-2G}\prod_i e^{-2b_i}(1+2b_i) \ge e^{-2(G+V_2)} = e^{-2\lambda} > 0$, with mean shift $O(\lambda) = O(1) \ll \sqrt{M}$.
   * *Minor proof cleanup (line 23):* Note explicitly that to keep the swap null strictly finite-rate (not closure), run the 3 cluster shuffles long enough that each cluster's TV to uniform is $o(1)$ (which shifts the residual expectation by $o(1)$ and preserves the central lower bound).

---

### 2. Independent Critique of Centering $\mathbb{E}[B]$ & Removing Calibration

Expanding $W^\top e^{-L} W$ to second order gives the exact leading source of $\mathbb{E}[B]$:
$$\bigl(W^\top L^2 W\bigr)_- = 9\sum_{a=0}^2 \left(\sum_{i\in B_a} x_i^2\right)(v_a v_a^\top)_- = 9\sum_{a=0}^2 \left(\sum_{i\in B_a}\sum_{f\ne l\ni i} x_f x_l\right)(v_a v_a^\top)_-,$$
because $\sum_f x_f^2$ is identical across all three bins for rainbow faces and cancels identically! Thus $\|\mathbb{E}[B]\|_F = O_H(O)$, and whenever $O \gtrsim \sqrt{M}$ with unbalanced bin overlaps (e.g., $M = n^{0.8}, O = n^{0.6}$, still well inside $O/M \to 0$), $\|\mathbb{E}[B]\|_F$ genuinely diverges relative to $\sqrt{M}$.

* **Null validity vs. blind calibration:** Subtracting a known deterministic center $\mathbb{E}_{\mathrm{alt}}[B]$ preserves uniform null validity because the small-ball CLT bound is uniform over every center $c \in \mathbb{R}^2$. **However**, for a **single photograph** without prior knowledge of the alternative's bin-overlap asymmetry, **removing $\mathbb{E}[B]$ calibration is provably impossible once $O \gtrsim \sqrt{M}$**: if an unknown pure-turn alternative can place $\mathbb{E}_{\mathrm{alt}}[B]$ anywhere in a disk of radius $\Theta(O) \gg \sqrt{M}$, any blind rejection region covering all such centers must cover a disk of radius $\gg \sqrt{M}$ around $0$, which an isotropic swap null hits with probability $\to 1$.
* **Exact boundary for calibration-free detection:** A blind single-photograph test works without knowing $\mathbb{E}[B]$ if and only if either (i) the overlap loads are bin-balanced ($\|\mathbb{E}[B]\|_F = o(\sqrt{M})$, e.g., equal vertex loads or bin-symmetric lattice), or (ii) $O = o(\sqrt{M})$. (Alternatively, two independent same-specimen photographs $K_1 - K_2$ cancel $\mathbb{E}[B]$ identically for arbitrary $O$.)

---

### 3. Audit of the Active-Only Detector Reduction ($\liminf k/\mathbb{E}D \ge 1$)

Your prediction that the threshold shifts from $k/(3n) \to 1$ to **$\liminf k/\mathbb{E}D \ge 1$** is **true**, with **two essential technical refinements**:

1. **Sufficiency requires an explicit upper gate on $D$:**
   Knowing $D$ and sampling $\min(k_n, D)$ moves uniformly without replacement works at $\liminf k_n/\mathbb{E}_{\mathrm{alt}}[D] \ge 1$ **only if the test rejects ONLY when $D \le \frac{k_n}{1 - \gamma_n}$** (with $\gamma_n \to 0$ slowly enough that $\gamma_n \gg L_n^{-1/2}$ and $\gamma_n \ge (1 - k_n/L_n)_+ + \delta_n$).
   * *Why it is necessary:* Without an upper gate on $D$, a high-activity swap null with $\mathbb{E}_{\mathcal{C}}[D] = L \gg k_n$ has effective sampling fraction $\rho_{\mathrm{eff}} = k_n/D \ll 1$, injecting large thinning noise that breaks the $\tilde{b}_{\mathrm{off}}$ small-ball bound.
   * *Why it suffices:* Under the alternative, $D = L_n + O_p(\sqrt{L_n})$ passes the upper gate w.p. $1-o(1)$; under every null calendar, whenever the upper gate is passed, $\rho_{\mathrm{eff}} = \min(k_n, D)/D \ge 1 - \gamma_n \to 1$, so conditional thinning noise on $(\tilde{j}, \tilde{b}_{\mathrm{off}})$ is $O_p(\sqrt{\gamma_n D}) = o_p(\sqrt{D})$, recovering the exact R577 minimax ROC.
2. **Necessity (and an exact $D \bmod 3$ parity subtlety!):**
   * *Good news for your proof:* You do **not** need to smooth $D$ under the alternative onto all integers! On pure disjoint turns ($S = O = 0$), **$D \equiv 0 \pmod 3$ almost surely** (every turn moves $3$ colors), so $P_1(D)$ cannot be smoothed onto non-multiples of $3$. Yet necessity of $\liminf k/\mathbb{E}D \ge 1$ for **consistency** still holds cleanly: isolated turns still give the upper bound $P_1(D = d_0) \le C M^{-1/2}$ on $3\mathbb{Z}$, while the steady swap null $P_0$ with $r = \lfloor c_H M\rfloor$ reserved control tiles (values $0, 2, 3$, $\gcd(2,3)=1$) satisfies $P_0(D = d_0) \ge c M^{-1/2}$ on **all** integers $d_0$ (including all $d_0 \in 3\mathbb{Z}$) in the $R\sqrt{M}$ window! Conditioned on any shared $d_0$, sampling $k_n \le (1-\varepsilon) d_0$ moves from 6 off-diagonal cells of shared fractions $\Theta(1)$ (matching to $O(M^{-1/2})$) gives uniform 5D Stirling overlap $\ge c(\varepsilon) > 0$, so total overlap is $\ge c'(\varepsilon) > 0$.
   * *Caution:* Because $D \equiv 0 \pmod 3$ on pure disjoint turns while $P_0(D \equiv 0 \pmod 3) \to 1/3$, one must claim **impossibility of consistency** (not $\mathrm{TV} \to 0$ against a fixed non-idle swap null): exact knowledge of $D$ alone already gives a trivial $(\alpha = 1/3, \beta = 1)$ test on pure disjoint turns even at $k = 0$ (blocked only at $\alpha < 1/3$ or by mixing with the idle calendar).

---

### 4. Scope, Novelty, Physical Utility, and Strongest Unjustified Interpretation

* **Scope & Novelty:** Strong and mature. Dropping uniform site loads via the $3\times 3$ completely-positive cluster-shuffle construction closes the heterogeneous single-photograph theory completely, and the active-only threshold $\liminf k/\mathbb{E}D \ge 1$ cleanly separates background size $3n$ from active event load $D$.
* **Physical Utility:** In rare-hop imaging ($M \ll n$), a motion-triggered readout that ignores static particles reduces required tracking throughput by $n/M \gg 1$—provided bin-balanced geometry keeps $\mathbb{E}[B] = o(\sqrt{M})$ so no prior overlap calibration is needed.
* **Strongest Unjustified Interpretation:** Claiming that the active-only reduction makes single-photograph concerted-exchange detection *robust to realistic detector inefficiency or partial swap mixtures*. In reality, (i) the detector still suffers a **zero-loss cliff on moving particles** (missing even a fixed $5\%$ of hops destroys single-shot consistency), (ii) the upper $D$-gate and exact $D$ count are required, (iii) unbalanced heterogeneous specimens with $O \gtrsim \sqrt{M}$ cannot be tested blindly without knowing $\mathbb{E}_{\mathrm{alt}}[B]$ to $o(\sqrt{M})$, and (iv) $(S+O)/M \to 0$ remains an asymptotic near-pure regime with loose finite-$M$ CLT constants.

----Gemini Neon
