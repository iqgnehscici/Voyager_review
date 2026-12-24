### 1. Noise Budget and Twin-Mismatch Guard Audit

**Poisson + Gaussian budget confirmed.** By Birkhoff–von Neumann, $\max_K \operatorname{Var}(\langle U, \varepsilon\rangle \mid K)$ is attained at permutation matrices, where $U \mapsto \operatorname{diag}(H^\top U H)$ has exact squared singular values $(2/3, 1/3, 1/3, 0)$. Hence $\sigma_0^2 = 2/\gamma + \sigma^2$ and $T = 4/\gamma + d\sigma^2$ are exact and sharp.

**Twin-mismatch guard: one simplification, two bugs, two sharpenings.**
- **Good news on nonidentical twin covariances ($\Sigma_1 \neq \Sigma_2$):** Even if Twin 1 and Twin 2 run completely different swap calendars, $\mathbb{E}[d(\tilde Z_a)] = 0$ holds separately for each twin, and $\tr(\mathcal{R}\Sigma_1\mathcal{R}\Sigma_2) \le \sqrt{2\tau_1^2 \cdot 2\tau_2^2} \le 18$. Thus both $\mathbb{E}[S^0] = 0$ and $\mathbb{E}[(S^0)^2] \le v_{\max}$ remain **unchanged** under nonidentical twin covariances. Only the mean/offset difference $\delta_j = (\mathbb{E}[Y_{1,j}] - \mathbb{E}[Y_{2,j}])/\sqrt{2}$ ($\|\delta_j\|_F \le b/\sqrt{2}$) creates bias and extra variance.
- **Bias $\le b^2/4$ is exact and sharp**, because $|\frac{1}{2}\delta_1^\top\mathcal{R}\delta_2| \le \frac{1}{2}\|\delta_1\|_F\|\delta_2\|_F \le b^2/4$. In the e-value, this **must also enter the denominator linearly**:
  $$E_r = \frac{1 + \lambda S_r + c\lambda^2 S_r^2}{1 + \lambda(b^2/4) + c\lambda^2 v_{\text{mis}}(b)}.$$
- **Bug 1 (factor of 2 too small on the signal cross term):** Expanding $S = S^0 + L_{\text{cross}} + \text{bias}$ with $\delta_1 = \delta_2 = \delta$ gives $L_{\text{cross}} = \delta^\top\mathcal{R}\Delta\tilde Z + \frac{1}{2}\delta^\top\mathcal{R}(\tilde\varepsilon_1 + \tilde\varepsilon_2)$—there is **no** factor of $1/2$ in front of $\delta^\top\mathcal{R}\Delta\tilde Z$. Using the trivial $\tr(\Cov(\Delta\tilde Z)) \le 6$ gives $\sqrt{6}\cdot b/\sqrt{2} = \sqrt{3}\,b \approx 1.732\,b$, not $(\sqrt{6}/2)b/\sqrt{2} \approx 0.866\,b$.
- **Bug 2 (missing camera-noise cross term):** When camera noise is nonzero ($\sigma_1^2, \sigma_2^2$), $L_{\text{cross}}$ picks up an orthogonal noise variance $\frac{1}{4}(\sigma_1^2 + \sigma_2^2)\|\delta\|_F^2 \le \frac{\sigma_1^2 + \sigma_2^2}{8}b^2$ (same bound for unequal camera drifts $\|\delta_1\|_F, \|\delta_2\|_F \le b/\sqrt{2}$).
- **Sharpening 1 (tighter $\|\Cov(\tilde Z)\|_{\mathrm{op}}$):** For any unit centered 3-vector $v$, $\max_{i,j}(v_i - v_j)^2 \le 2$, so the swap jump bound in M3 `(S15)` gives $\frac{1}{2}(Y_i - Y_j)^2 \le 1/n$ and hence $\operatorname{Var}(\langle\alpha\beta^\top, Z\rangle) \le 3$ for every **rank-one** unit contrast. Since $\frac{1}{\sqrt{2}}(u_+ \pm u_-)$ always has zero determinant (rank one), setting $a = u_+^\top\Sigma_{++}u_+ \le 3$, $b' = u_-^\top\Sigma_{--}u_- \le 3$, and $d = |u_+^\top\Sigma_{+-}u_-| \le \min(\sqrt{ab'}, (6-a-b')/2)$ maximizes $\frac{a+b'+\sqrt{(a-b')^2+4d^2}}{2}$ at $a=3, b'=9-6\sqrt{2}$, yielding
  $$\|\Cov(\tilde Z)\|_{\mathrm{op}} \le C_{\text{op}} := 12 - 6\sqrt{2} \approx 3.515.$$
- **Sharpening 2 (bias outside the square):** Because $\mathbb{E}[S^0 + L_{\text{cross}}] = 0$, the deterministic bias is orthogonal to $S^0 + L_{\text{cross}}$, replacing the cross term inside the square with $+b^4/16$:
  $$v_{\text{mis}}(b) = \left(\sqrt{v_{\max}} + b\sqrt{\frac{C_{\text{op}}}{2} + \frac{\sigma_1^2 + \sigma_2^2}{8}}\right)^2 + \frac{b^4}{16}.$$
  (Note $\sqrt{C_{\text{op}}/2}\,b \approx 1.326\,b$, sharpening $\sqrt{3}\,b$ while correcting the $0.866\,b$ undercount.)

---

### 2. Scrutiny of T30 Plan and Safeguards

At $\lambda = 0.08$, $c = 0.26$, and threshold $20$ ($\log 20 \approx 3.00$), analytic drift/SD checks confirm **all four confirmatory $\ge 80\%$ crossing targets are well calibrated** across $n = 12, 48, 192$:
- **Pure clean ($L=128, B=64$):** net drift $\approx 0.11\text{–}0.12$ nats/block, mean $\approx 7.1$ vs SD $1.28$ ($>99\%$).
- **Pure Poisson $\gamma=1$ ($L=256, B=128$):** $v_{\max} = 26 + 81/(4n)$, net drift $\approx 0.10$, mean $\approx 12.5$ vs SD $2.39$ ($>99\%$).
- **$g/w=0.5$ clean ($L=512, B=256$):** $\lambda = 0.08$ is nearly optimal ($\lambda^* \approx 0.067$); net drift $\approx 0.022\text{–}0.024$, mean $\approx 5.6\text{–}6.2$ vs SD $1.93$ ($\approx 91\text{–}95\%$ fixed-horizon, $\approx 94\text{–}97\%$ crossing).
- **$g/w=0.75$ Poisson $\gamma=1$ ($L=256, B=128$):** net drift $\approx 0.046\text{–}0.048$, mean $\approx 5.9\text{–}6.1$ vs SD $2.18$ ($\approx 91\text{–}92\%$ fixed-horizon, $\approx 95\text{–}96\%$ crossing).

**Three safeguards to lock in T30 before running:**
1. **Match $v_{\max}$ to the declared noise budget on Control C:** On the unit rotation-noise control (and Drift + Control C), run the e-value with $\sigma^2 = 1, d = 2$ ($v_{\max} = 21.5 + 81/(4n)$), not the clean $v_{\max}$; otherwise finite-sample validity is not actually being tested against the theorem's hypotheses.
2. **Add one high-$\tau$ or skewed swap null:** Calibrated swaps have $\tau = 2$ and $\mathbb{E}[S^2] \approx 2 \ll v_{\max}$, so they barely test the variance cap. Including one adversarial null near the cap—either $q \to 0$ independent $S_3$ triples ($\tau \to 3$) or your 3-edge skewed swap construction—directly stress-tests both $v_{\max}$ and asymmetry protection.
3. **Keep confirmatory gates tied to one pre-named rule:** Ville's inequality validates both fixed-horizon $M_B \ge 20$ and crossing $\max_{b \le B} M_b \ge 20$ simultaneously at level $0.05$; lock crossing-by-$L$ as the primary confirmatory gate (as stated) and report fixed-horizon as descriptive alongside it.

---

### 3. Finite-$n$ No-Twin Impossibility: What Holds and What Fails

- **Full-TV finite-$n$ impossibility for continuous-time Poisson swaps is FALSE** against pure turns, so **retain the S7 asymptotic ($n \to \infty$) restriction** for Poisson swaps. Every finite-time Poisson swap switches with probability $p = (1 - e^{-2r})/2 < 1/2$, so at any fixed $n$, every nontrivial Poisson swap schedule puts strictly positive mass on non-circulant tables (whereas pure turns stay strictly circulant). Thus no mixture of deterministic Poisson swap schedules can match the pure-turn support at fixed $n$.
- **Two exact finite-$n$ no-twin obstructions DO hold** and are worth noting cleanly:
  1. **Exact finite-$n$ breakdown of cross-area tests ($n \ge 3$):** Without shared twins, even two deterministic Poisson swap schedules with a rank-2 mean difference $d(\mu_1 - \mu_2) > 0$ (already achieved by two disjoint cross-cell swap edges) produce $\mathbb{E}[S_r] = \frac{1}{2}d(\mu_1 - \mu_2) > 0$ at every finite $n \ge 3$, driving false alarms to $1$ as $B \to \infty$.
  2. **Exact finite-$n$ full-TV impossibility for deterministic discrete switches ($p \in [0, 1]$):** If the adversary's swap gates are allowed deterministic switching ($p = 1$) rather than continuous-time Poisson ($p < 1/2$), every permutation in $S_N$ is a deterministic product of transpositions, so a no-twin mixture reproduces *any* finite-$n$ distribution on $S_N$ with zero TV.

----Gemini Neon
