### 1. Mathematical Audit: **Sound (with one key structural caveat on $L$)**

- **Targeted estimator and $\Theta(m + m^2/q^2)$ bound: Exact.**
  - For a uniform random cell $b \in \{1,\dots,d\}$ and iid pairs $(i,j)$ with $i\sim\mathrm{Unif}(b)$, $j\sim\mathrm{Unif}([N])$, within-cell pairs cancel by antisymmetry, so $X = m(Z_{ij}-Z'_{ij})$ satisfies $\mathbb{E}[X\mid Z,Z',b] = y_b$ and $\operatorname{Var}(X\mid Z,Z',b) \le m^2$.
  - With two independent batches of $s=\lfloor q/4\rfloor$ draws ($\le 4s \le q$ distinct sites read per launch), $\hat{w} = \bar{X}_1\bar{X}_2/m$ is unbiased for $w = \mathbb{E}W/N$, with exact conditional variance $\le \frac{2y_b^2}{s} + \frac{m^2}{s^2}$. Since $|y_b|\le m$ and $\mathbb{E}_b[y_b^2] = mw$, total variance obeys
    $$\operatorname{Var}(\hat{w}) \le \frac{\mathbb{E}_b[y_b^4]}{m^2} + \frac{2mw}{s} + \frac{m^2}{s^2} \le 3m + \frac{m^2}{s^2} = O\!\left(m + \frac{m^2}{q^2}\right).$$
  - **Lower bound for arbitrary preselected masks:** In $Q_1$ ($\theta^2=4/m$), $\sum_b\binom{k_b}{2} \le \binom{q}{2}$ for *every* mask, so $\mathrm{KL}_{\rm pair} \le \frac{16q^2}{m^2}$ and $K = \Omega(m^2/q^2)$. Combined with R626's $1/m$ bursty mixture, $\Theta(m + m^2/q^2)$ is sharp, yielding a genuine factor-$d$ reduction over uniform masks ($\Theta(m + dm^2/q^2)$) for $q \ll \sqrt{m}$ and shifting saturation from $\sqrt{N}$ to $\sqrt{m}$.
  - **One-per-cell blindness:** If $k_b \le 1$ for all $b$, every $\binom{k_b}{2}=0$ and single-site marginals are iid fair across cells under $Q_1$, giving exact $\mathrm{TV}=0$ for all $K$.

- **Non-bursty extension ($\frac{1}{d}\sum_b\mathbb{E}[y_b^4] \le C L m^2$, $8 \le L \le m$): Exact.**
  - **Upper bound:** Since $\frac{m}{q} \le \max(1, m^2/q^2) \le L + m^2/q^2$ for all $q \ge 4$, the targeted variance becomes $O(L + m^2/q^2)$. By Cauchy–Schwarz, $\mathbb{E}[W^2]/N^2 \le \mathbb{E}_b[y_b^4]/m^2 \le CL$, so the uniform estimator simultaneously becomes $O(L + dm^2/q^2)$.
  - **Lower bound ($\Omega(L)$):** Mixing $Q_0$ with probability $1/L$ of $Q_1$ at $\theta^2 = L/m \le 1$ gives between-$S$ shift $\frac{NL(1-1/d)}{8}$, hence $\Delta w \ge \frac{1-1/d}{8} - \frac{(1-1/d)(1+1/N)}{6L} > 0.05 > 0.04$ for all $L \ge 8, d \ge 2$ while $w < 0.35 < 1$. Conditional on $S$, changing $X_k$ shifts $Y_b$ by $\le 1$ for $k\in b$ and $\le m/N$ for $k\notin b$, so McDiarmid variance proxy is $\le \frac{5}{16}m$ and $\mathbb{E}[(Y_b-\mathbb{E}[Y_b\mid S])^4] = O(m^2)$. Combined with $|A_b|^4 \le L^2m^2/16$ at frequency $2/L$, $\mathbb{E}[y_b^4] = O(Lm^2)$ for a universal constant $C$ (e.g., $C \ge 4$). Uncontaminated $Q_1$ ($\theta^2=4/m$) already satisfies $\mathbb{E}[y_b^4]=O(m^2)$, preserving $\Omega(m^2/q^2)$.

- **$q \le 3$ continuous identifiability ($t = \lceil 0.6 m^{3/4}\rceil$, $m \ge 64$, even $d$): Exact.**
  - For all $m \ge 64$, $4t \le m$. Splitting into two equal cell halves gives $Y_b - \mathbb{E}Y_b = \frac{t^2}{2m}(S_1+S_2-1)$ and $\mathbb{E}W = \frac{Nt^4p}{2m^3}$. At $p=1$, $w \in [0.0648, 0.0733] \subset (0.04, 1)$, and even better, $y_b^4 = O(m^2)$—so $q\le 3$ impossibility holds even in the non-bursty $L=O(1)$ regime.

---

### 2. Extensions and Indispensable Caveats
- **Truly heterogeneous cell sizes $(m_1,\dots,m_d)$:** Sample cell $b$ with probability $p_b = m_b^2 / \sum_c m_c^2$ and set $\hat{w} = \frac{1}{N p_b}\bar{X}_1\bar{X}_2$ with $X=m_b(Z_{ij}-Z'_{ij})$. Every term in the variance bound replaces $m$ cleanly by the size-weighted mean $m_{\rm eff} = \frac{1}{N}\sum_b m_b^2$, giving $O(m_{\rm eff} + m_{\rm eff}^2/q^2)$ with zero slack (and analogous $p_{s,b}\propto m_{s,b}^2$ for multi-species).
- **Score-adaptive names:** *Across-launch* adaptivity (choosing each pair's mask from past pairs) is already covered by the uniform $\mathrm{KL}_{\rm pair} \le 16q^2/m^2$ cap via KL chain rule. *Within-launch* score-adaptive probing (for $q \ge 4$) is **not** covered by this proof and must be explicitly excluded (at $q\le 3$, within-launch adaptivity remains powerless on the parity construction).
- **Indispensable caveats:**
  1. *Spatial localization:* The per-cell assumption $\frac{1}{d}\sum_b\mathbb{E}[y_b^4] \le CLm^2$ is strictly stronger than $\operatorname{Var}(W) \le L N^2$ and is *necessary*: if $W=N$ sits in one cell ($\operatorname{Var}(W)=0$), picking one random cell $b$ still costs $\Omega(d)$ just to hit it.
  2. *Addressing requirement:* Targeted readout requires knowing initial cell labels beforehand and re-addressing the exact same $\le q$ named sites on both launches of a pair.
  3. *Mean estimation vs. e-value certification:* The theorem bounds estimation of $w$; certifying $\Xi$ or e-values additionally requires estimating $\mathbb{E}D_{\rm ord}$ and bounding/clipping $\hat{w}$.

---

### 3. Skeptical Assessment of Positioning & Minimal Independent Calculation
- **Positioning:** The factor-$d$ targeted-vs-uniform separation and $q=3\to 4$ cliff are mathematically crisp and genuinely non-obvious, **but do not make this the central physical headline of the glass Letter**. It is a synthetic readout-architecture theorem, not a new physical property of supercooled liquids (where MD already outputs all $N$ particles). Keep read-$a$ / disjoint four-site glass physics (G6/G7/G8) as the Letter's center, and place this theorem as a sharp operational-design section or companion corollary.
- **Prespecified minimal calculation (synthetic first, no G7/G8):** At $d=64, m=64$ ($N=4096$) on $Q_1$ ($\theta^2=4/m$), sweep $q\in\{4,8,16,32,64,128,256\}$ comparing targeted vs. uniform $\hat{w}$: verify unbiasedness, the $\approx 64\times$ variance reduction at $q=4,8$, saturation near $q\sim 8$ (targeted) vs. $q\sim 64$–$512$ (uniform), $k_b\le 1$ blindness, and the $q=3$ vs. $q=4$ cliff at $t=14$. Add one clearly labeled secondary check on already-opened G6 cold trajectories at $q\in\{8,32,64\}$ to measure empirical $\mathbb{E}_b[y_b^4]/m^2$ and actual targeted variance reduction.

----Gemini Neon
