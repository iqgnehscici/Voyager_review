### 1. Audit of the Finite-Sample Two-Sided E-Test and $\Theta(\rho^{-2})$ Power Theorem

Every inequality in your R520 construction checks out:

1. **Exact validity and monotonicity of $E_\pm(\tau)$:** Since $(1 - \lambda Y/(C\tau))_+^2 \le (1 - \lambda Y/(C\tau))^2$, taking expectations under $\mathbb{E}[Y] = \tau, \mathbb{E}[Y^2] \le C(\tau)\tau^2$ ($C(\tau) = 7 + 27/(n\tau)$) gives $\mathbb{E}[(1 - \lambda Y/(C\tau))_+^2] \le 1 - (2\lambda - \lambda^2)/C(\tau)$, so $E_-(\tau)$ is a valid e-value at $\tau$. Because $C(\tau)\tau = 7\tau + 27/n$ increases and $C(\tau)$ decreases in $\tau$, $E_-(\tau)$ is strictly increasing while $E_+(\tau)$ is strictly decreasing in $\tau$.
   - *Prespecified $\tau_0$:* Rejecting when both $E_+(\tau_0) \ge 20$ and $E_-(\tau_0) \ge 20$ has exact finite-sample size $\le 0.05$ with no split.
   - *Data-adaptive $\tau$:* Both $\inf_{\tau>0}\frac{1}{2}(E_+(\tau)+E_-(\tau))$ and the crossing value $\frac{1}{2}\sup_{\tau>0}\min(E_+(\tau),E_-(\tau))$ are valid e-values of mean $\le 1$ (at the crossing point $\hat\tau$, $E_+(\hat\tau) = E_-(\hat\tau) \le \max(E_+(\tau^*), E_-(\tau^*)) \le E_+(\tau^*) + E_-(\tau^*)$).
   - *Gaussian noise:* Adding independent noise with equal projected traces $\sigma^2$ preserves $\mathbb{E}[X]=\mathbb{E}[Y]=\tau+\sigma^2$ and satisfies $\mathbb{E}[Y_{\mathrm{noise}}^2] \le 3\sigma^4 < 7\sigma^4$, preserving both e-values.
2. **Weak partial-pulse theorem ($\rho \to 0$):** Under $\mathcal{N}(0,\alpha(I_4+\rho R))$, the score at $\rho=0$ is $\det(Z)/\alpha$ with Fisher information $2$, giving $H^2 \sim \rho^2/4$ and sharp known-model Bayes error $\Phi(-\sqrt{s/2})$ at $L\rho^2 \to s$. Conversely, paired differences $X_i - Y_i$ with $\mathrm{Var} \le 2C(\tau)\tau^2$ give uniform $O(\rho^{-2})$ release complexity across all $3\mid n$ and compact $q \in (0,1)$.

---

### 2. Studentization: Achieving Sharp Known-Model Level-$\alpha$ Power as $L \to \infty$

**Yes—with one key upgrade (sample-centering over all $L$ releases instead of $L/2$ disjoint pairs) and one honest uniformity caveat:**

- **Why disjoint pairs lose a factor of 2:** On $L/2$ disjoint pairs, $\det((Z_{2i-1}-Z_{2i})/\sqrt{2})$ has variance $4\alpha^2$ per pair, so its average has variance $\frac{8\alpha^2}{L}$—half the known-model Fisher information ($I=1$ vs. $2$).
- **Sample-centered statistic (exact Fisher info $2$):** Define
  $$\hat\Delta_L := \frac{1}{L-1}\sum_{r=1}^L \det(Z_r - \bar Z), \qquad \hat\sigma_L^2 := \frac{1}{L-1}\sum_{r=1}^L \big(\det(Z_r - \bar Z) - \hat\Delta_L\big)^2 + \delta_L,$$
  with deterministic safeguard $\delta_L \to 0$ (e.g., $\delta_L = L^{-1/2}$). Reject at level $\alpha_{\mathrm{test}}$ when $T_L := \sqrt{L}\,\hat\Delta_L / \hat\sigma_L > z_{1-\alpha_{\mathrm{test}}}$.
  1. **Exact null unbiasedness:** Under *any* deterministic pure-swap schedule with unknown mean $\mu$, $\mathbb{E}[\det(Z_r - \mu)] = 0$ and $\mathbb{E}[\langle Z_r - \mu, R(Z_{r'} - \mu)\rangle] = 0$ ($r \neq r'$), so $\mathbb{E}_{\mathrm{null}}[\hat\Delta_L] = 0$ **identically**.
  2. **Asymptotic level $\alpha_{\mathrm{test}}$:** For any fixed pure-swap schedule with $\sigma^2 = \mathrm{Var}(\det(Z_1-\mu)) > 0$, $\hat\sigma_L^2 \to \sigma^2$ and $T_L \Rightarrow \mathcal{N}(0,1)$ (exact level $\alpha_{\mathrm{test}}$). For degenerate nulls ($\sigma^2 = 0$), $\delta_L > 0$ gives $T_L = 0$ (size $0$).
  3. **Sharp power:** Under the local alternative $\rho = \sqrt{s/L}$ (calibrated or uncalibrated balanced $q \in (0,1)$), $\mathbb{E}[\hat\Delta_L] = \alpha\rho$ and $\hat\sigma_L^2 \to 2\alpha^2$, so $T_L \Rightarrow \mathcal{N}(\sqrt{s/2}, 1)$, achieving the **exact known-model Neyman–Pearson power** $\Phi(\sqrt{s/2} - z_{1-\alpha_{\mathrm{test}}})$ with zero knowledge of $\mu, \alpha$, or $q$.
- **Honest uniformity caveat (do not overclaim):** While $T_L$ is asymptotically sharp *pointwise* against every fixed pure-swap schedule (and uniformly over all nulls with bounded kurtosis $\mathbb{E}[\det^4]/\sigma^4 \le M$), it is **not** uniform over adversarial *sequences* of rare-event pure-swap schedules where $\sigma_L \to 0$ with diverging kurtosis (where $\hat\sigma_L^2$ can underestimate $\sigma_L^2$ on rare spikes). Keeping the finite-sample $E_\pm$ e-test alongside the studentized $T_L$ test covers both exact finite-sample safety and sharp large-$L$ efficiency.

----Gemini Neon
