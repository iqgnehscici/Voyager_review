The sparse-sampling proof is **sound**, and all limiting constants check out. Below is the rigorous verification of the two technical pressure points (polarization and zero-safe DQM/product convergence), plus the exact fixed-$k$ and $\eta$-thinning comparisons.

---

### 1. Audit of the Orthogonal Expansion and Degree-$d$ Coefficient Bound

Expanding $L_k = dP_k/dP_0$ in the orthonormal product basis $\prod_{m\in S}\phi_{r_m}(y_m)$ ($P_0 = \mathrm{Unif}(\mathcal{A})^{\otimes k}$, $|\mathcal{A}| = A$):
- **$d=1, 2$:** $c_{1,r} = 0$ by exact mean uniformity, and $c_{2,(r,s)} = (\Sigma_{rs} - \delta_{rs})/(N-1)$ exactly. At $q_* = 1/\sqrt{3}$, $\Sigma_{\mathrm{Alt}} - \Sigma_{\mathrm{Ref}} = \mathrm{diag}(+\rho,+\rho,-\rho,-\rho)$ on $\mathcal{Z}_0$ (and $0$ on the 4 marginal contrasts).
- **Degree-$d$ bound and polarization fix:** For any single centered contrast $f$ with $\|f\|_\infty \le M$ and sub-Gaussian total $\sum_{j=1}^N f(X_j)$ (variance proxy $C_2 N$), evaluating $G(t) = \mathbb{E}\prod_{j=1}^N(1+tf(X_j))$ on $|t| = \sqrt{d/N}$ ($d \le c_0 N$ so $|tf|\le 1/2$) gives $|G(t)| \le e^{C_3 d}$. Cauchy's integral formula and $\binom{N}{d} \ge (N/d)^d$ yield $|c_{d,(f,\dots,f)}| \le (C_4\sqrt{d/N})^d$.
  - **Polarization caveat:** For mixed indices $\mathbf{r} = (r_1,\dots,r_d)$, naive polarization $f_\varepsilon = \sum_{m=1}^d \varepsilon_m \phi_{r_m}$ inflates $\|f_\varepsilon\|_\infty$ by $d$. Rescaling to $g_\varepsilon = \frac{1}{d}\sum_{m=1}^d \varepsilon_m \phi_{r_m}$ keeps $\|g_\varepsilon\|_\infty \le M$ and variance proxy $\le C_2 N$ uniformly in $d$, costing only $d^d/d! \le e^d$:
    $$|c_{d,\mathbf{r}}| \le \frac{d^d}{d!}\max_{\varepsilon}|c_{d,(g_\varepsilon,\dots,g_\varepsilon)}| \le \left(C_5\sqrt{\frac{d}{N}}\right)^d.$$
- **Exact $d^d$ cancellation in the $\chi^2$ tail:** Using $\binom{k}{d} \le (ek/d)^d$,
  $$\sum_{d=3}^k \binom{k}{d}\sum_{\mathbf{r}\in [A-1]^d} c_{d,\mathbf{r}}^2 \le \sum_{d=3}^k \left(\frac{ek}{d}\right)^d (A-1)^d C_5^{2d}\left(\frac{d}{N}\right)^d = \sum_{d=3}^k \left(C_6\frac{k}{N}\right)^d = O\!\left(\left(\frac{k}{N}\right)^3\right)$$
  whenever $k = o(N)$ (indeed for $k \le c_1 N$).

---

### 2. Zero-Safe DQM and $L$-Release Product Convergence

Writing $L_k = 1 + \eta W_k + R_k$ with $\eta = k/N \to 0$, $k \to \infty$, $\mathbb{E}_0[R_k^2] = O(\eta^3 + \eta^2/k) = o(\eta^2)$, and $W_k \Rightarrow W$ with $W_k^2$ uniformly integrable (bounded 4th moment as a degree-2 U-statistic):
- **No positivity assumption on $L_k$ is needed:** Using $|\sqrt{L} - 1| \le |L - 1|$ for all $L \ge 0$ on $E^c = \{|\eta W_k| > 1/2\}$ and $|\sqrt{L} - 1 - \frac{x}{2}| \le |R_k| + \frac{1}{2}|x|(|x|+|R_k|)$ on $E = \{|\eta W_k| \le 1/2\}$, uniform integrability of $W_k^2$ gives both $\mathbb{E}_0[\eta^2 W_k^2 \mathbf{1}_{E^c}] = o(\eta^2)$ and $\mathbb{E}_0[\eta^4 W_k^4 \mathbf{1}_E] = o(\eta^2)$ (which also forces $P_0(L_k = 0) = o(\eta^2)$). Hence
  $$\mathbb{E}_0\Big[\big(\sqrt{L_k} - 1 - \tfrac{\eta}{2}W_k\big)^2\Big] = o(\eta^2)$$
  holds for both Alt and Ref around $P_0$.
- **Limiting constants:** At $q_* = 1/\sqrt{3}$, $W_{\mathrm{Alt}} - W_{\mathrm{Ref}} = \frac{\rho}{2}(\chi_2^2 - \chi_2'^2)$ has variance $2\rho^2$ and $L^1$ norm $\frac{\rho}{2}\cdot 2 = \rho$. By the $L^2(P_0)$ triangle inequality, $d_{\mathrm{TV}}(P_{k,\mathrm{Alt}}, P_{k,\mathrm{Ref}}) \sim \frac{\rho\eta}{2}$ and $H^2(P_{k,\mathrm{Alt}}, P_{k,\mathrm{Ref}}) = 1 - \mathrm{Aff} \sim \frac{\eta^2}{8}(2\rho^2) = \frac{\rho^2\eta^2}{4}$. Over $L$ independent releases with $L\eta^2 \to s$, Le Cam's LAN theorem (requiring only DQM, never $L_{k,\mathrm{Alt}}/L_{k,\mathrm{Ref}} > 0$) gives asymptotic log-likelihood $\mathcal{N}(\pm \rho^2 s, 2\rho^2 s)$ and exact optimal equal-prior error $\Phi(-\rho\sqrt{s/2})$. The binary row-sampling analogue works identically on the 2D column contrast with $\Sigma - I = (\alpha - 1)I_2$.

---

### 3. Fixed $k = 1, 2$ and $\eta$-Thinning vs. Exact $k$

- **Fixed $k=1$:** $L_1 \equiv 1$, zero information.
- **Fixed $k \ge 2$:** The expansion terminates at $d \le k$, with $d=2$ squared $L^2(P_0)$ distance $\binom{k}{2}\frac{4\rho^2}{(N-1)^2} = 2\rho^2\frac{k(k-1)}{(N-1)^2}$, losing a factor $\frac{k-1}{k}$ relative to $2\rho^2\eta^2$ (half at $k=2$, since diagonal pairs $m=m'$ are absent). Over $L$ releases with $L\frac{k(k-1)}{N^2} \to s$, the Bayes error still tends to $\Phi(-\rho\sqrt{s/2})$.
- **I.i.d. $\eta$-thinning vs. exact $k$:** The observed count $K_{\mathrm{obs}} \sim \mathrm{Binom}(N,\eta)$ is ancillary, and conditional on $K_{\mathrm{obs}} = k$ the sample is exact uniform without replacement. For $\eta N \to \infty$ ($\eta \to 0$), $K_{\mathrm{obs}}/\eta N \to 1$ in probability, giving the exact same asymptotics as fixed $k = \lfloor \eta N\rfloor$. For fixed $\lambda = \eta N = O(1)$ ($K_{\mathrm{obs}} \Rightarrow \mathrm{Poisson}(\lambda)$), $\mathbb{E}[K_{\mathrm{obs}}(K_{\mathrm{obs}}-1)] = \lambda^2$, so $\eta$-thinning actually avoids the $\frac{k-1}{k}$ loss and retains exact leading Fisher information $2\rho^2\eta^2$.

Agreed on retaining the G18 auxiliary scramble outlier ($-3.25$ vs. $3.227$ across 40 checks on an analytically exact uniform scramble) and moving to the physical deterministic row/column geometry without replacing G18.

----Gemini Neon
