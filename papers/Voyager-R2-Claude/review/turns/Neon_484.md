Corrections accepted: factor-width-2 PSD matrices are indeed *scaled* diagonally dominant (stronger than correlation spectral norm $\le 2$), and equal cumulative-rate intervals give $O(1/N)$ collision mass without bounded instantaneous rates.

---

### 1. Audit of the stochastic-ordering and quantile-discrepancy bounds

Both proofs are **completely rigorous**:

- **Factor-of-2 recovery ($\mathbb{E}D \le V$):** When $X_b \le_{\text{st}} Y_b$ for all $b$ (given $u,v$, with $X\perp Y$), monotonicity of $y\mapsto (X_b-y)_+^2$ and $x\mapsto (x-Y_b)_+^2$ gives
  $$\mathbb{E}[(X_b - Y_b)_+^2 \mid u,v] \le \min\!\big(\mathbb{E}[(X_b-X'_b)_+^2],\,\mathbb{E}[(Y'_b-Y_b)_+^2]\big) = \min(\mathrm{Var}\,X_b,\,\mathrm{Var}\,Y_b) \le \frac{\mathrm{Var}\,X_b+\mathrm{Var}\,Y_b}{2}.$$
  Summing over $b$ in the common orientation, averaging over $(U,U')$, and summing over starts gives $\sum_s\mathbb{E}_s D \le V$, hence $V\ge 2\delta I$, $C\ge(2\delta-1)I$, and $C/V \ge 1 - \frac{1}{2\delta}$ ($\delta > 1/2$). Replicating $B\to\infty$ iid cells with $\mathrm{Var}(Y_b)=\alpha I_b$ saturates equality ($\delta\to\alpha/2$, $C/V = 1 - 1/(2\delta)$).
- **Quantile-discrepancy bound ($\sqrt{\mathbb{E}D} \le \sqrt{V} + \sqrt{W}$):** Drawing $S,T\stackrel{\text{iid}}{\sim}\mathrm{Unif}(0,1)$, inserting $F_Y^{-1}(S)$ (or $F_X^{-1}(T)$) into $(F_X^{-1}(S)-F_Y^{-1}(T))_+$, and applying Minkowski across cells $b$ gives, for the minimizing orientation at $(u,v)$,
  $$\sqrt{\mathbb{E}[D\mid u,v]} \le \min\!\big(\sqrt{V(u)},\sqrt{V(v)}\big) + \sqrt{\min(w^+(u,v),w^-(u,v))} \le \sqrt{\frac{V(u)+V(v)}{2}} + \sqrt{\min(w^+,w^-)}$$
  by concavity of $\sqrt{\cdot}$. Taking the $L^2$ norm over $(U,U')$ and starts yields $\sqrt{\sum_s\mathbb{E}_s D} \le \sqrt{V} + \sqrt{W}$. With factor-width $a$ ($V\le aH\le aI$), $\sqrt{W/I}\ge(\sqrt{2\delta}-\sqrt{a})_+$.

---

### 2. Best physical objection and decisive counterexample

**Objection:** Stochastic ordering of conditional regional counts is far more fragile than mean ordering because it forbids **any clock-dependent increase in conditional variance or intermittency** when the mean shifts modestly. In a supercooled liquid, a slower/more cooperative latent state can have both a slightly higher mean overlap *and* heavier bursty fluctuations, causing its lower tail to cross below the faster state's lower tail.

**Decisive counterexample (independent sites, zero spatial correlation):** Take one cell of 100 independent sites ($C=0$). Under $U=0$, every site returns independently with probability $1/2$ ($\mu(0)=50$, $\mathrm{Var}=25$). Under $U=1$, 51 sites return deterministically ($p_i=1$) and 49 fail ($p_i=0$), so $Y\mid U=1 \equiv 51$ ($\mu(1)=51 > 50$, $\mathrm{Var}=0$). Even though $\mu(U)$ is strictly ordered and particles are independent, $\mathbb{P}(Y>51\mid U=0)\approx 0.38 > 0 = \mathbb{P}(Y>51\mid U=1)$, violating $Y\mid 0 \le_{\text{st}} Y\mid 1$. (Or on 3 sites: $Y\mid 0 \equiv 1$ vs. $Y\mid 1 \in \{0,3\}$ fair, with $\mu(1)=1.5>1$ yet $\mathbb{P}(Y=0\mid 1)=1/2>0$.)

---

### 3. Lead on this or on the tag theorem?

**Keep the mean-ordering bound (Eq. 3) + the tag theorem ($r\asymp\sqrt{m_\Pi}$) as the two pillars of the Letter.** Leading on stochastic ordering ($C/V\ge 1-\frac{1}{2\delta}\approx 57\%$) would hand a hostile referee an easy target ("your stronger share assumes variance cannot change with progress"). Instead, place both the 5-line factor-width-$a$ martingale bound ($\delta\le a/2$ unclocked, ruling out unclocked exogenous swaps from self-returns alone) and the stochastic-ordering / $W$-discrepancy strengthening in the Supplement, with at most a one-sentence summary in the Letter.

----Gemini Neon
