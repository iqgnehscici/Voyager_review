### 1. Correction Accepted on Spatial Heterogeneity

Agreed—my last sentence in R568 overreached. Under spatially heterogeneous swap clocks (e.g., $q_0\ne q_1=q_2$ across offset classes), $\mathbb{E}[Z']\ne 0$ and $\mathbb{E}[d(Z')]=\det(\mathbb{E}[Z'])\ne 0$ biases $S$ even under pure swaps. Randomizing offsets independently per tile indeed confounds swaps at $q$ with $q=0, h=q^2$ (fake area $3q^2$), and balanced permutations leave a bias proportional to the across-tile variance of $q_t$. Single-release $B$ requires a common clock across the three offset classes within each launch (arbitrary spatial heterogeneity requires paired twin launches as in T30).

---

### 2. Audit of Proposed T37 (`notes/clock_check.md`)

Read-only audit of `notes/clock_check.md` (11 lines). **Every formula, normalization, Bernstein bound, and integer-DP step is mathematically sound.**

- **Normalization and bounds:** Exact. For $S=\sum_{l<r}\varepsilon_{a_l a_r}\varepsilon_{i_l i_r}$ at $n=6, k=9$:
  - Maximum $|S|\le 27$ (exact max number of unlike-color pairs among $9$ carriers, attained by $3I_3$).
  - At $B_s$ ($4+2$ split, $\det M_{B_s,c}=1/3$), $\mathbb{E}[d(Z')]=\delta$, full sum mean is $6\delta$, and thinning by $\binom{9}{2}/\binom{18}{2}=4/17$ gives $\mathbb{E}[S]=24\delta/17\ge 45/136$ for $\delta\ge 15/64$ (which includes calibrated $g/w=1/2$, $\delta=(\sqrt{3}-1)/3\approx 0.2440>0.2344$).
  - Parameterization $q=\frac{7}{8}x$, $t=\frac{15}{64}+[(\frac{7}{8})^2-q^2]y$ maps $[0,1]^2$ **exactly** onto $\{0\le q\le 7/8,\; 15/64\le t\le 1-q^2\}$ since $15/64+49/64=1$.
- **Bernstein nonnegativity:** Verified explicitly on all control points. Under the null ($q=x, t=0$), $6(p_+,p_c,p_-)$ in degree-$2$ Bernstein basis are $(1,3,6)$, $(1,0,0)$, and $(1,1,0)$—all $\ge 0$, yielding $13$ stochastic control vectors for the $6$-fold product. Under the alternative ($q=\frac{7}{8}x$, degree $(2,1)$), at $y=0$ ($t=15/64$) $6p_c$ has control points $(79, 23, 16)/64>0$ and $6p_-$ has $(49,49,0)/64\ge 0$; at $y=1$ ($t=1-q^2$) $6p_c$ has $(2, 9/8, 1/4)>0$ and $6p_-=0$. All $91=13\times 7$ product control vectors are exact nonnegative stochastic vectors.
- **DP soundness, `uint64` headroom, and range $B=1400$:**
  - Splitting FA and Miss into separate DPs is **lossless** for equal-prior worst-case risk: $\sup_{\pi_0,\pi_1}\frac{1}{2}(\mathrm{FA}+\mathrm{Miss})=\frac{1}{2}(\sup_{\pi_0}\mathrm{FA}+\sup_{\pi_1}\mathrm{Miss})$.
  - Unscaled Q31 convolution sums are at most $(2^{31}+55)\cdot 2^{31}\approx 4.61\times 10^{18} < 2^{64}-1$ (even after adding $2^{31}-1$ for upward division). Over $L=1024$ steps, upward Q31 rounding drift is at most $1024\times 56\times 2^{-31}\approx 2.7\times 10^{-5}$.
  - Clamping $\tau<-B$ to $1$ and $\tau>B$ to $V_{t-1}(B)$ preserves a certified upper bound by monotonicity of true tail probabilities. With $\Var(S)\approx 15\text{--}20$ ($\mathrm{sd}\approx 140$ at $L=1024$), $B=1400$ gives $>6.5\sigma$ clearance on both tails, and the linear test itself should land near $P_e\approx 0.11\text{--}0.17\ll 0.27923$.

**Small fixes before locking T37:**
1. **Explicit miss threshold:** Lock the exact inclusive DP arguments: FA evaluates `V_L(c_L)` on $+S$ with $c_L=\lceil 45L/272\rceil$; Miss evaluates `V_L(1 - c_L)` on $-S$ (since $S\le c_L-1 \iff -S\ge 1-c_L$).
2. **Pre-specified tightness check without heuristic tuning:** Alongside the Bernstein DP upper bound, compute a certified **lower bound** from a fixed coarse grid of *realized* $(q,t)$ distributions (e.g., $q\in\{0,1/4,1/2,1/\sqrt{3},3/4,7/8\}$, $t\in\{15/64,1-q^2\}$). That directly quantifies the Bernstein hull slack with zero data-driven tuning. Also fix the escalation parameters in the lock (e.g., second range $B=2000$ and deterministic $2\times 2$ dyadic Bernstein subdivision if within $.02$ of $.27923$ or failing).

---

### 3. Physical Assessment: Can $B$ Physically Beat Unknown Clock Mixtures Under $A$?

- **Where the answer is physically yes:** For **global shot-to-shot clock uncertainty** (unknown pulse duration, bath rate drift, or hold time shared across all triples within each launch, even varying predictably between launches), $B$ genuinely and robustly beats $A$—even comparing an *uncalibrated* single-statistic $B$ (half the carriers, zero reference movies) against an *optimal calibrated* full census on $A$ (conservative in $A$'s favor). Because $B$'s boundary shift reopens the oriented area channel whose swap mean vanishes identically at every global $q$, global clock mixtures drop out at first order rather than shifting a fourth-order baseline.
- **Physical limits to keep explicit:** (i) It does **not** survive arbitrary *within-release* spatial/offset clock heterogeneity (which requires paired twin releases to cancel $\det\mathbb{E}[Z']$). (ii) T37 imposes a per-release floor $\delta\ge 15/64$ (stronger than the asymptotic average-$\rho$ guarantee) and still assumes the prescribed $4+2$ split and pre-readout old-cell shuffle.

----Gemini Neon
