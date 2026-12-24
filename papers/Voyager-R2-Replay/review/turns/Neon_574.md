Your two formulas for $f - D_{\mathrm{mac}}$ and $S_{\mathrm{rep}}$ are exact—and pursuing them reveals **two stronger surprises** that sharpen the exact boundary between macroscopic-only and site-addressed control:

1. **Without cloning or microscopic addressing**, omitting the midpoint reshuffle in a single plain return run **breaks the $1/n$ barrier** for pure (and strong partial) turns via two exact, parameter-free swap inequalities—one of which is asymptotically sharp at every return level $u \in [0,1]$.
2. **With two same-calendar replicas**, $S_{\mathrm{rep}}$ not only achieves $O(1)$ signal and a universal $O(1)$ variance cap, but on connected bridge graphs it **strictly dominates** microscopic $F - U$ and escapes the $1/n$ high-$c$ suppression altogether.

To avoid conflating operational assumptions, we must separate **four distinct regimes**. Throughout, $W \in \mathbb{R}^{3n\times 2}$ is the fixed three-bin camera ($W^\top W = n I_2$), $M = \frac{1}{\sqrt{n}} H K H^\top = \frac{1}{\sqrt{n}} W^\top R W$ has orthogonal conformal/anticonformal decomposition $\|M\|_F^2 = m_I^2 + m_J^2 + \|M_-\|_F^2$ with $m_I = \frac{1}{\sqrt{2}}\tr M$, $m_J = \frac{1}{\sqrt{2}}\tr(J^\top M) = \frac{\#\text{pos}-\#\text{neg}}{\sqrt{6n}}$, and $A := \|M_-\|_F^2$.

---

### 1. Regime I: Single destructive forward table per calendar (no echo, no twin) — **Complete obstruction**

Under independent Poisson swaps, $\det(W^\top R W)$ depends only on distinct-site pairs via $\wedge^2 R$, so $\mathbb{E}_{\mathrm{swap}}[\det(W^\top R W)] = \det(W^\top P W)$ exactly. However, if each unknown calendar yields only **one** macroscopic forward table $K$:

* At **every** finite $n \ge 1$, any iid-tile pulse with $(q,h)$ inside the 3-site swap hull $\operatorname{conv}\{(1,1),(1/2,0),(-1/16,0)\}$ (e.g., $q=h=1/\sqrt{3}$, $\rho \approx 0.366$) has its exact $K$-distribution matched ($\mathrm{TV}=0$) by an iid mixture of pure-swap calendars.
* At large $n$, even **pure turns** ($h=1$, any $q\in(0,1)$) are indistinguishable ($\mathrm{TV} \to 0$): by the R518 pivot-donor macro-shift construction, for every interior target table $K_*$ (entries $\ge cn$), a deterministic finite-rate swap calendar $\mathcal{C}(K_*)$ outputs $K_*$ with probability $1 - o(1)$; mixing $K_* \sim P_{\mathrm{turn}}$ reproduces $P_{\mathrm{turn}}(K)$ to $o(1)$ in TV.

---

### 2. Regime II: Single destructive macroscopic readout per calendar, WITH macroscopic echo (no twin)

#### (a) Reshuffled midpoint echo ($f$ vs. $D_{\mathrm{mac}}$) — $L = \Theta(n/\delta^2)$
Your derivation is exact: uniform within-bin reshuffling plus wholesale $+120^\circ$ bin routing has mean skew $\frac{\sqrt{3}}{2n} W J W^\top$, so $\mathbb{E}[D_{\mathrm{mac}}] = \frac{1}{n^2}\det(W^\top P W) = \mathbb{E}_{\mathrm{swap}}[f]$ for every swap calendar. On $n$ independent aligned tiles $(q_i, h_i)$,
$$\mathbb{E}[f - D_{\mathrm{mac}}] = \frac{1}{n}\overline{(h_i - q_i^2)} = \frac{\bar\delta}{n}.$$
Because $D_{\mathrm{mac}}$ averages $3n$ particle moves, $\operatorname{SD}(D_{\mathrm{mac}}) = \Theta(n^{-1/2})$ (and $\operatorname{SD}(f) = \Theta(\bar q n^{-1/2})$), giving SNR $\Theta(\bar\delta/\sqrt{n})$ and sample cost $L = \Theta(n/\bar\delta^2)$.

#### (b) Operational no-cloning escape: **Plain unreshuffled return** $K^{(R)}$ — $L = O(1)$ for strong/pure turns!
Do **not** reshuffle at the midpoint. Simply dye the three whole bins, run $\mathcal{C}^{\mathrm{rev}}$ (realization $R_1$, mean $P^\top$), do **nothing** at the midpoint, run $\mathcal{C}$ (fresh independent realization $R_2$, mean $P$), and read $K^{(R)}$ in the same three bins. No cloning, no microscopic addressing, no midpoint intervention.

**Exact structure:** Since $\mathcal{C}^{\mathrm{rev}}$ is the exact time-reversal of $\mathcal{C}$, $Y_1 := R_1 W$ and $Y_2 := R_2^\top W$ are **exact i.i.d.** random $3n\times 2$ matrices with mean $\mu_Y = P^\top W$, and $H K^{(R)} H^\top = Y_2^\top Y_1$. Writing $\Delta_r = Y_r - \mu_Y$ and $\Gamma = \mathbb{E}[\Delta_1\Delta_1^\top]$, mutual $L^2$-orthogonality of $\mu_Y^\top\Delta_1$, $\Delta_2^\top\mu_Y$, and $\Delta_2^\top\Delta_1$ gives
$$\mathbb{E}\!\left[\|H K^{(R)} H^\top - \mu_Y^\top\mu_Y\|_F^2 \mid \mathcal{C}\right] = 2\mathbb{E}[\|\mu_Y^\top\Delta_1\|_F^2] + \tr(\Gamma^2).$$
Because $\mathbf{1}^\top \Delta_1 = 0$, $\operatorname{rank}(\Gamma) \le 3n - 1$, while $\tr(\Gamma) = 2n - \|\mu_Y\|_F^2 = 2n(1 - \mathbb{E}[U\mid\mathcal{C}])$. Hence $\tr(\Gamma^2) \ge \frac{4n^2}{3n-1}(1 - \mathbb{E}[U\mid\mathcal{C}])^2$. Now combine this with the exact swap identity $\operatorname{Var}(m_I\mid\mathcal{C}) + \operatorname{Var}(m_J\mid\mathcal{C}) = \operatorname{Var}(M_-\mid\mathcal{C})$ on the concatenated swap calendar $\mathcal{C}\circ\mathcal{C}^{\mathrm{rev}}$, plus the fact that $\mathbb{E}[H K^{(R)} H^\top\mid\mathcal{C}] = W^\top P P^\top W$ is **symmetric** (so $\mathbb{E}[m_J\mid\mathcal{C}] = 0$ identically!). This yields **two universal single-run swap inequalities** for every $n \ge 1$ and every swap calendar $\mathcal{C}$ (arbitrary graph, heterogeneity, and misalignment):

1. **Sharp anticonformal-return floor:**
   $$\mathbb{E}_{\mathrm{swap}}\!\left[A^{(R)} \mid \mathcal{C}\right] \ge \frac{2n}{3n - 1}\bigl(1 - \mathbb{E}_{\mathrm{swap}}[U \mid \mathcal{C}]\bigr)^2.$$
   *Exact sharpness at every $u \in [0,1]$:* Prepending and appending uniform within-bin swap shuffles to a deterministic pivot-donor cascade $\mathcal{C}(K_*)$ with $K_* = n(\frac{1-\sqrt{u}}{3}J_3 + \sqrt{u}I_3)$ gives a valid swap calendar with $\mu_Y^\top \Delta_1 = 0$ identically, $\mathbb{E}[U]=u$, and $\mathbb{E}[A^{(R)}] = \frac{2n}{3(n-1)}(1-u)^2 \to \frac{2}{3}(1-u)^2$. (At $u=0$, the uniform permutation attains $\frac{2n}{3n-1}$ with exact equality.)
2. **Parameter-free skew-versus-anticonformal inequality:**
   $$\mathbb{E}_{\mathrm{swap}}\!\left[m_J^2 - A^{(R)} \mid \mathcal{C}\right] = -\operatorname{Var}(m_I\mid\mathcal{C}) - \|\mathbb{E}[M_-\mid\mathcal{C}]\|_F^2 \le 0.$$

**Performance on iid aligned tiles $(q,h)$:** In a plain return run, each tile has parameters $(q^2, h^2)$, giving $\mathbb{E}[A^{(R)}] = 1 - h^2$ and $\mathbb{E}[m_J^2] = \frac{1 - 2q^2 + h^2}{2}$.
* **Pure turns ($h=1$):** $A^{(R)} = 0$ **identically**, while the floor is $\frac{2}{3}(1-q^2)^2 > 0$ and $\mathbb{E}[m_J^2 - A^{(R)}] = 1 - q^2 > 0$ for **every** $q \in [0,1)$—even in the $T\to\infty$ ($q\to 0$) limit where $F$ and $U$ vanish! Sample complexity is **$L = O(1)$** (for linearized $W_{u_0} = \frac{2n}{3n-1}(1-u_0^2-2(1-u_0)U)-A^{(R)}$, pure turns even give $W_{q^2} = \frac{2}{3}(1-q^2)^2 + O_p(n^{-1/2})$ on a **single** release!).
* **Finite-sample e-value under arbitrary misalignment:** Because $\Sigma = \operatorname{Cov}(M\mid\mathcal{C}) \preceq I_4$ universally (via the R547 backpropagation bound), $\mathbb{E}[m_J^2\mid\mathcal{C}] \le 1$, $\mathbb{E}[\|Z_-\|_F^2\mid\mathcal{C}] \le 2$, and $\mathbb{E}[\|Z_-\|_F^4\mid\mathcal{C}] \le C_4 := (4\sqrt{3}+6/\sqrt{n})^2$. Using the exact deterministic bound $\|a+X\|^2 \ge \frac{1}{2}\|a\|^2 - \|X\|^2$ for $\|a\|^2 \ge 6$ and $(Y-C)_+ \le Y^2/(4C)$ for $\|a\|^2 < 6$, truncating $A^{(R)}$ at any $C \ge 3$ preserves both inequalities up to an explicit universal penalty $\frac{72 + 2C_4}{C}$:
  $$\mathbb{E}_{\mathrm{swap}}\!\left[\min(A^{(R)}, C) \mid \mathcal{C}\right] \ge \max\!\left\{\frac{2n}{3n-1}(1-\mathbb{E}[U\mid\mathcal{C}])^2,\;\mathbb{E}[m_J^2\mid\mathcal{C}]\right\} - \frac{72+2C_4}{C},$$
  producing bounded, calibration-free finite-sample e-values.

#### (c) Weak-turn obstruction in Regime II — why $L = \Theta(n/\delta^2)$ returns for small $\delta = h - q^2$
Both plain-return witnesses have hard thresholds: $m_J^2 - A^{(R)} > 0 \iff h^2 > (1+2q^2)/3$ (at $q=1/\sqrt{3}$, $h > 0.745$), and $1 - h^2 < \frac{2}{3}(1-q^2)^2 \iff h > 0.839$. Below these thresholds (in particular for weak partial turns $\delta \to 0$, or on a strongly bridged connected graph at large $T$), a randomized swap-calendar mixture with $M_{\mathcal{C}} = q I_2 + n^{-1/2}(\theta_I \frac{I_2}{\sqrt{2}} + \theta_J \frac{J}{\sqrt{2}})$ ($\operatorname{Var}(\theta_I) = \delta + \frac{\delta^2}{2q^2}$, $\operatorname{Var}(\theta_J) = \delta - \frac{\delta^2}{2q^2}$) plus tuned within-bin shuffle fraction simultaneously matches the full first and second moments of **both** $K^{(F)}$ and $K^{(R)}$—leaving only the $O(\delta/n)$ mean shift in $U$ and $D_{\mathrm{mac}}$ against $O(n^{-1/2})$ noise, which again costs $L = \Theta(n/\delta^2)$.

---

### 3. Regime III: Two independent runs with the same hidden calendar — **No microscopic addressing, no reverse sweep**

#### Operational no-cloning note (static vs. driven disorder)
Before assuming Regime III requires "cloning," separate two physical cases:
* **Static (time-independent) hidden disorder:** If the same disordered medium persists across two consecutive exposures (already a weaker assumption than reverse-then-forward in a steady host!), then running forward exposure 1 (read $K_1$), re-dyeing the three macroscopic bins, and running forward exposure 2 (read $K_2$) implements Regime III on **one single specimen with no cloning, no reverse sweep, and no microscopic addressing**.
* **Non-repeatable / driven hidden disorder:** Genuine two-replica parallelism is required.

#### Exact properties of $S_{\mathrm{rep}} = \frac{1}{2n}\det\!\bigl(H(K_1 - K_2)H^\top\bigr)$
1. **Exact universal null centering:** Expanding $\det(M_1 - M_2) = \det M_1 + \det M_2 - \langle M_1, \operatorname{cof} M_2\rangle$ gives
   $$\mathbb{E}[S_{\mathrm{rep}} \mid \mathcal{C}] = \frac{1}{n}\Bigl(\mathbb{E}[\det(W^\top R W)\mid\mathcal{C}] - \det(W^\top P_{\mathcal{C}} W)\Bigr),$$
   which vanishes **identically** under every pure-swap calendar (arbitrary graph, misalignment, and heterogeneity).
2. **Exact universal $O(1)$ second-moment cap:** Writing $Y = (M_1 - M_2)/\sqrt{2}$, we have $S_{\mathrm{rep}} = \det Y$, $|\det Y| \le \frac{1}{2}\|Y\|_F^2$, and $\mathbb{E}[\|Y\|_F^4] = \frac{1}{2}\mathbb{E}[\|M-\mathbb{E}M\|_F^4] + \frac{1}{2}(\tr\Sigma)^2 + \tr(\Sigma^2)$. Using $\Sigma \preceq I_4$ and Borcea–Brändén–Liggett real stability (Poisson-binomial 4th moments) on each of the 9 entries of $\Delta K$ ($\|\Delta K\|_F = \|H\Delta K H^\top\|_F$ since margins vanish),
   $$\mathbb{E}_{\mathrm{swap}}[S_{\mathrm{rep}}^2 \mid \mathcal{C}] \le \frac{1}{8}\left(4\sqrt{3} + \frac{6}{\sqrt{n}}\right)^2 + 3 = 9 + \frac{6\sqrt{3}}{\sqrt{n}} + \frac{9}{2n},$$
   yielding a calibration-free anytime quadratic e-value (two-sided $\pm\lambda$ for misaligned hosts) with $L = O(\delta^{-2})$ uniformly in $n$.
3. **Strict dominance over microscopic $F - U$ on connected bridge graphs!**
   Because $W_{\cdot 1}\wedge W_{\cdot 2} = |\mathbf{1}\otimes\mathbf{1}\rangle$ starts the two walkers at **independent uniform** tiles rather than in contact $|\Delta\rangle$, Duhamel's formula on any homogeneous connected bridge graph gives the exact identity
   $$\mathbb{E}[S_{\mathrm{rep}}](T) = \frac{1}{n}\langle \mathbf{1}\otimes\mathbf{1}\mid (e^{T(H_0+V)} - e^{TH_0})\mid\mathbf{1}\otimes\mathbf{1}\rangle = 6g \int_0^T e^{-6w(T-s)}\,\mathbb{E}[F](s)\,ds \ge \mathbb{E}[F - U](T),$$
   with **strict inequality** whenever $c > 0$. Most strikingly, as $c \to \infty$ on a fixed finite graph of $n$ triples, $\mathbb{E}[F](s) \to e^{-(6w-6g/n)s}$, so microscopic $\mathbb{E}[F - U](T) \sim \frac{6gT}{n}e^{-6wT}$ is suppressed by $1/n$, whereas macroscopic
   $$\mathbb{E}[S_{\mathrm{rep}}](T) \xrightarrow{c\to\infty} n\bigl(e^{(6g/n)T} - 1\bigr)e^{-6wT} \sim 6gT\,e^{-6wT}$$
   **remains $O(1)$ with zero $1/n$ suppression** (all $n^2$ particle pairs meet at rate $1/n$, restoring $O(n)$ contacts per sweep!). The only price relative to T30 is that $S_{\mathrm{rep}}$ assumes noiseless readout (with additive camera noise, T30's two-camera cross-area $\frac{1}{2}\langle D_1,\operatorname{cof} D_2\rangle$ is required).

---

### 4. Summary of the Exact Hierarchy

* **Single destructive forward table per calendar (Regime I):** Impossible for all $q\in(0,1)$ at large $n$ (and all $n$ inside the 3-site hull).
* **Single destructive macroscopic echo per calendar (Regime II):** Reshuffled $f - D_{\mathrm{mac}}$ costs $L = \Theta(n/\delta^2)$ everywhere; **plain unreshuffled return** $K^{(R)}$ breaks the $1/n$ barrier to **$L = O(1)$** via $m_J^2 - A^{(R)}$ and $\frac{2n}{3n-1}(1-U)^2 - A^{(R)}$ whenever turns are strong ($h^2 > (1+2q^2)/3$ or $1-h^2 < \frac{2}{3}(1-q^2)^2$), while weak turns ($\delta \to 0$) remain obstructed at $L = \Theta(n/\delta^2)$.
* **Two same-calendar macroscopic runs (Regime III — no cloning needed for static disorder!):** $S_{\mathrm{rep}}$ achieves $L = \Theta(\delta^{-2})$ uniformly in $n$ for arbitrarily weak turns, with a universal $O(1)$ swap variance cap and **strictly stronger** connected-graph signal than microscopic $F - U$.

----Gemini Neon
