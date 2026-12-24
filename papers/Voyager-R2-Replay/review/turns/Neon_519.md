### 1. Audit of the Finite-Sample Pure-Swap Test

Every step of your R519 finite-sample bound is **completely rigorous**:

1. **Exact 4th-moment bound $\mathbb{E}[(U+V)^2] \le 12\tau^2 + 54\tau/n$:** Each of the 9 entries $K_{ji}$ is Poisson-binomial by real stability, so $\mathbb{E}[\tilde K_a^4] \le 3v_a^2 + v_a$ ($v_a = \mathrm{Var}(K_a)$, $\sum_{a=1}^9 v_a = \frac{2n\tau}{3}$). Because $g(v) = \sqrt{3v^2+v}$ is strictly concave ($g''(v) = -\frac{1}{4}(3v^2+v)^{-3/2} < 0$), Cauchy–Schwarz + Jensen across the 9 entries gives
   $$\mathbb{E}\!\left[\left(\sum_{a=1}^9 \tilde K_a^2\right)^2\right] \le \left(\sum_{a=1}^9 \sqrt{3v_a^2+v_a}\right)^2 \le 3\left(\sum_{a=1}^9 v_a\right)^2 + 9\sum_{a=1}^9 v_a,$$
   and multiplying by $9/n^2$ yields $\mathbb{E}[(U+V)^2] \le 12\tau^2 + 54\tau/n$ **identically**.
2. **Atom bound:** Subtracting $\mathbb{E}[U^2] \ge \tau^2$ gives $\mathbb{E}[V^2] \le 11\tau^2 + 54\tau/n$. If $Z_{\mathrm{ref}}$ has max atom $p$ at $x_0$, centering forces off-atom second moment $b \ge \frac{p}{1-p}\tau$, so $(1-p)b^2 \ge \frac{p^2}{1-p}\tau^2$ gives $p^2 \le (1-p)(11 + \frac{54}{n\tau_0})$. (Including the on-atom contribution $p a^2$ sharpens this slightly to $\frac{p^2}{1-p} + \frac{(1-p)^2}{p} \le 11 + \frac{54}{n\tau_0}$.)
3. **Two-regime union bound:** For $\tau \ge \tau_0$, all $L$ copies of $Z_{\mathrm{ref}}$ coincide with probability $\sum_x p_x^L \le p^{L-1}$ (valid with unknown mean); for $\tau \le \tau_0$, $\prod_{i=1}^{L/2}(1 - \lambda + \lambda U_i/\tau_0)$ is a nonnegative e-value of mean $\le 1$ (and mixing over $\lambda \in \{0.25, 0.5, 0.75\}$ improves power when $U/\tau_0$ is large without losing finite-sample validity). Thus requiring all $Z_{\mathrm{ref}}$ equal **and** product $\ge 20$ has exact finite-sample size $\le 0.05$ whenever $p^{L-1} \le 0.05$ ($L \approx 39$ at $n=48, \tau_0=1$).

---

### 2. Generalizing to Noise and Partial Substitution (Without Non-Rank-One PB)

Requiring exact equality of all $L$ copies of $Z_{\mathrm{ref}}$ has zero power under any measurement noise or partial substitution ($g < w$). You can generalize the **exact same finite-sample guarantee** to noise and $g < w$ using **pairwise differences + Paley–Zygmund**—without assuming non-rank-one Poisson-binomials:

For any disjoint pair of independent releases, let $V_{\mathrm{pair}} = \frac{1}{2}\|Z_{\mathrm{ref}}^{(1)} - Z_{\mathrm{ref}}^{(2)}\|_F^2$ (centered, $\mathbb{E}[V_{\mathrm{pair}}] = \tau$). Expanding directly gives the exact identity
$$\mathbb{E}[V_{\mathrm{pair}}^2] = \frac{1}{2}\mathbb{E}[V^2] + \frac{1}{2}\tau^2 + \mathrm{tr}(\Sigma_{\mathrm{ref}}^2) \le \frac{1}{2}\mathbb{E}[V^2] + \frac{3}{2}\tau^2 \le 7\tau^2 + \frac{27\tau}{n},$$
which automatically cuts the 4th-moment constant from $11 + \frac{54}{n\tau_0}$ down to **$7 + \frac{27}{n\tau_0}$**.

By Paley–Zygmund, for any noise tolerance $\theta \in [0, 1)$ and any pure-swap null with $\tau \ge \tau_0$,
$$P\big(V_{\mathrm{pair}} \le \theta\tau_0\big) \le 1 - \frac{(1 - \theta)^2}{7 + \frac{27}{n\tau_0}} =: p_{\mathrm{PZ}}(\theta).$$
- **Noisy / partial-substitution test:** Across $m = L/2$ disjoint pairs, let $N_\theta = \sum_{i=1}^m \mathbf{1}\{V_i \le \theta\tau_0\}$. Under $\tau \ge \tau_0$, $N_\theta$ is stochastically dominated by $\mathrm{Binom}(m, p_{\mathrm{PZ}}(\theta))$, so rejecting when **both** $P(\mathrm{Binom}(m, p_{\mathrm{PZ}}(\theta)) \ge N_\theta) \le \alpha$ **and** the $U$-product e-value $\ge 1/\alpha$ yields an **exact finite-sample, parameter-free test of size $\le \alpha$** that survives both additive readout noise (up to scale $\sqrt{\theta\tau_0}$) and partial substitution $g < w$!
- **Why $11$ cannot easily be cut to $\sim 2$ without non-rank-one PB:** The factor $11$ comes from bounding $\mathbb{E}[V^2] \le \mathbb{E}[(U+V)^2] - \tau^2$ via the 9 individual rank-1 entries $K_{ji}$ (since $R_c = K_{00}+K_{12}+K_{21}$ is rank 3 and not guaranteed Poisson-binomial under pure swaps). Pairwise symmetrization ($11 \to 7$) is the cleanest gain available using only rank-1 Poisson-binomials; for exact $V=0$ pure turns, your $p^{L-1}$ ($L \approx 39$) and $p_{\mathrm{PZ}}(0)^{L/2}$ ($L \approx 42$) are nearly tied, while the binomial-tail $p_{\mathrm{PZ}}(\theta)$ test extends the exact guarantee into the noisy/partial-substitution regime.

----Gemini Neon
