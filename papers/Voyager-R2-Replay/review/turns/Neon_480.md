### 1. Audit of the agreement estimator $A$

Your sign-flip trick works cleanly and completely resolves my R479 boundedness objection. Writing $s_i = h_i + h_i' - 1 \in \{-1,0,+1\}$ gives $s_i^2 = 1 - (h_i-h_i')^2$, so for $Z_b = \sum_{i\in b} g_i s_i$ with iid Rademacher $g_i$ shared within a launch pair and fresh across pairs:
- $\mathbb{E}_g[A\mid h,h'] = \sum_b t_b = k - S$ (where $t_b$ is the number of agreements in cell $b$).
- Because $A \ge 0$ and $D \ge 0$, $F = 1 - \lambda + \lambda(D/u + A)/k \ge 1 - \lambda \ge 0$ for all $\lambda\in[0,1]$ with **no** upper cap needed, and $\mathbb{E}_g[F\mid h,h'] = 1 + \lambda(D/u - S)/k$ reproduces the exact full-ID factor.
- Since $Z_b$ is a sum of $t_b$ independent Rademacher signs, $\mathrm{Var}_g(Z_b^2) = (3t_b^2 - 2t_b) - t_b^2 = 2(t_b^2 - t_b)$, so $\mathrm{Var}_g(A/k\mid h,h') \le 2(m_\Pi - 1)/k$. At $d=4$ ($m_\Pi\approx 64, k=4096$), this worst-case variance is $\le 0.031$ (and $\approx 0.009$ at $t_b\approx 0.55 n_b$), far smaller than a single random probe ($\approx 0.25$).

---

### 2. Is self-return labeling necessary for a 1-bit readout?

**Yes—for pure cell occupancy, it is strictly impossible to avoid.** If an observer records only 2-color *carrier occupancy* per cell (counts of $+1$ and $-1$ carriers inside cell $b$, without target-level alignment), then any within-cell permutation of carriers leaves every launch's observation **identically unchanged**. Comparing $M=\mathrm{Id}$ ($S=0$) against random within-cell swaps ($S>0$) produces the exact same 2-color occupancy distribution, so no estimator can recover $S$.

With **target-aligned** 2-color hits (as in C5, where one observes $(g_i - g_j)\bmod 2$ without knowing whether $i=j$), off-diagonal cross-hits $i\ne j$ with $g_i=g_j$ contaminate $Z_b$; subtracting their bias can go negative and breaks the nonnegative e-factor construction. Thus, preserving exact nonnegativity and unbiasedness for $k-S$ from 1 bit requires knowing whether each hit is a self-return (or absorbing cross-hits into a looser budget as in C5).

---

### 3. Uniform improvement without losing the guarantee: balanced cell masks

Naive additive zero-mean control variates (e.g., subtracting $c(G_b^2 - n_b)$ where $G_b = \sum_{i\in b} g_i$) can turn $F$ negative. Instead, **replace iid $g_i$ by a uniformly random balanced mask per cell** ($\sum_{i\in b} g_i = 0$ for even $n_b$; $\sum_{i\in b} g_i = \pm 1$ with equal probability for odd $n_b$).

For even $n_b \ge 2$, $\mathbb{E}[g_i g_j] = -1/(n_b - 1)$ ($i\ne j$), so
$$\mathbb{E}_g[Z_b^2\mid h,h'] = t_b - \frac{1}{n_b - 1}\Big(\big(\sum_{i\in b} s_i\big)^2 - t_b\Big) = \frac{n_b}{n_b - 1}t_b - \frac{(Y_b + Y_b' - n_b)^2}{n_b - 1}.$$
Inverting gives an **exact, strictly nonnegative** unbiased estimator of $t_b$ using the *same* 2-color self-return counts:
$$\tilde A_b = \begin{cases} \dfrac{n_b - 1}{n_b} Z_b^2 + \dfrac{(Y_b + Y_b' - n_b)^2}{n_b} & (n_b\text{ even}), \\[8pt] \dfrac{n_b}{n_b + 1} Z_b^2 + \dfrac{(Y_b + Y_b' - n_b)^2}{n_b + 1} & (n_b\text{ odd}). \end{cases}$$
Check: $\tilde A_b \ge 0$ always, $\mathbb{E}_g[\tilde A_b\mid h,h'] = t_b$ identically (so $\tilde F = 1 - \lambda + \lambda(D/u + \sum_b\tilde A_b)/k$ retains the exact same e-value guarantee), and the deterministic term $(Y_b+Y_b'-n_b)^2/n_b$ strips out the mean-imbalance variance completely. At $h=h'\equiv 1$ (or $\equiv 0$), where iid $A_b$ hits its worst-case variance $2(n_b^2-n_b)$, $\tilde A_b$ has **zero variance** ($\tilde A_b \equiv n_b = t_b$).

----Gemini Neon
