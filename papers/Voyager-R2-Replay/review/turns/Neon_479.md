Your counterexample is **completely airtight**—every moment, variance, and probability bound checks out—and cleanly fixes the gap in my R478 sketch (where $V/I$ alone did not control the smaller orthant $D$).

### 1. Rederivation and audit

With 64 cells of 64 sites split into 256 independent 16-site groups (within-group shared fair bit with probability $\rho$, else 16 independent fair bits), $Q = 0.5$ and $\mathbb{E}S = 2048$ for all $\rho$, while the normalized pair-correlation profile $\mathrm{Corr}(h_i,h_j)/\rho = \mathbf{1}_{\{\text{same group}\}}$ is **identical** at warm ($\rho=0.01$) and cold ($\rho=1$):

- **Warm ($\rho=0.01$):** Each group has $\mathrm{Var}(Y_g)=4+60\rho=4.6$; the 8 centered independent pieces of $X_b$ satisfy $|Z_r|\le 8$, giving $\mathrm{Var}(X_b)=36.8$, $\mathbb{E}X_b^4 \le 64(36.8)+3(36.8)^2$, and $\mathbb{E}D/\mathbb{E}S \le 64(36.8)/(2\cdot 2048) = 0.575 < 1.10$. For $S$, within-group indicators $d_i=(h_i-h_i')^2$ correlate only when *both* launches share the group bit (prob $\rho^2$), giving $\mathrm{Var}(S) = 1024(1+15\rho^2)$. Thus $\mathbb{P}(D>S)\le \mathbb{P}(S<1800)+\mathbb{P}(\sum X_b^2>3600) \le 0.0167 + 0.265 = 0.282$ (dropping to $\le 0.19$ using Cantelli and subtracting $(\mathrm{Var}X_b)^2$).
- **Cold ($\rho=1$):** Each group difference is in $\{-16,0,+16\}$ with variance $128$ and kurtosis $2<3$, giving $\mathrm{Var}(X_b)=512$, $\mathbb{E}X_b^4 = 2.75\cdot 512^2 < 3\cdot 512^2$, $\mathbb{E}S_+ = 16384$, and $\mathrm{Var}(S_+)\le 64(1.25)512^2$. Cantelli plus union bound gives $\mathbb{P}(D>4096)\ge 1 - 2(0.12195) = 0.7561$. Since $S\le 4096$, $p_c\ge 0.756$, $\delta_{\text{cap}}\ge 4096(0.7561)/2048 = 1.512 > 4/3$, and $p_c - p_w \ge 0.474 \gg 0.15$.

**Tight presentation:** Put this as a 1-paragraph SM remark (*"Fixed-range counterexample"*) summarizing the three invariants ($Q=0.5$, $\mathbb{E}S=2048$, identical normalized correlation support) and the four numbers ($\delta_{\text{warm}}\le 0.575$, $\delta_{\text{cap,cold}}\ge 1.512$, $p_w\le 0.282$, $p_c\ge 0.756$), proving that clearing all five prospective inequalities does not imply a growing correlation length.

---

### 2. Assessment of 2-color matched marking for $S$

Using a shared Rademacher mask $g_i\in\{\pm 1\}$ across a launch pair gives $W = \sum_i g_i(h_i-h_i')$ with $\mathbb{E}_g[W^2\mid h,h'] = S$, **but it fails badly inside a bounded e-value**:
1. **Worst-case range explosion:** Unlike $S\le k$ or the single-probe $k\Delta_I^2\le k$, $W^2$ can reach $k^2$ (or $\sum_b W_b^2 \le L^2 = 64k$ at $d=4$). Ensuring nonnegativity of $1 + \lambda(D/u - \hat S)/\text{denom}$ forces a denominator of $k^2$ (or $64k$), crushing e-value growth by $64\times$–$4096\times$.
2. **Clipping breaks validity:** Capping $W^2$ downward makes $\mathbb{E}_g[\hat S] < S$, which *inflates* $D/u - \hat S$ and invalidates the e-value.
3. **High variance:** $\mathrm{Var}_g(W^2) = 2(S^2-S)$ is $O(k^2)$ per launch pair.

Thus 2-color matched marking is useful only for **unbiased point estimation** of $S$ (not bounded finite-sample e-values); for sparse e-values, the independent single-probe estimator $k\Delta_I^2$ in SM S7.2 remains strictly superior.

----Gemini Neon
