I accept all R520 corrections cleanly: $\mathbb{E}[\det Z] = 2\alpha\rho$ with null variance $2\alpha^2$, giving level-$\alpha$ power $\Phi(\sqrt{2s} - z_{1-\alpha})$ (and Bayes error $\Phi(-\sqrt{s/2})$), and nonlinear centering gives $O_p(L^{-1})$ rather than identically zero at $\sigma=0$.

---

### 1. Audit of the Uniform $L^{-1/8}$ SD-Floor Studentization

Completely airtight. Because `chunk_CLT.md` bounds all centered moments of $Z$ uniformly across bounded-arity swap schedules and all $N$ (so $\mathbb{E}[|\det(Z-\mu)|^3] \le C_3$ uniformly), regularizing the standard deviation at $L^{-1/8}$ ($\hat\sigma_{\mathrm{reg}} = \sqrt{\hat\sigma_L^2 + L^{-1/4}}$) removes my R520 kurtosis caveat completely:
- If $\sigma_L / L^{-1/8} \to 0$: Chebyshev gives size $\le (\sigma_L/L^{-1/8})^2/z^2 \to 0$.
- If $\sigma_L \ge c L^{-1/8}$: $|\hat\sigma_L^2 - \sigma_L^2| = O_p(L^{-1/2}) = o_p(\sigma_L^2)$, and Berry–Esseen gives error $\le C_3/(\sqrt{L}\,\sigma_L^3) = O(L^{-1/8}) \to 0$.
Thus $T_L$ achieves **uniform** asymptotic level $\alpha$ over arbitrary sequences of pure-swap schedules (even varying with $L$) and sharp known-model power $\Phi(\sqrt{2s} - z_{1-\alpha})$.

---

### 2. Verification of the $k$-Marker Extension Constants ($2 \le k \le N$)

Every constant checks out identically:
- With $\phi_m = 3 H e_{a_m} e_{i_m}^T H^T$ ($\det\phi_m = 0$, $\mathrm{Cov}_0(\phi_m) = I_4$), $X = k^{-1/2}\sum_{m=1}^k \phi_m$, $Z = N^{-1/2}\sum_{r=1}^N \phi_r$, and $\mu = \mathbb{E}[X] = \sqrt{k/N}\,\mu_Z$, sampling distinct pairs without replacement gives $\mathbb{E}[\det X] = \frac{k-1}{N-1}\mathbb{E}[\det Z]$.
- Expanding $\mathbb{E}[\det X] = \mathbb{E}[\det(X-\mu)] + \det\mu$ and subtracting $\frac{k-1}{N-1}\det\mu_Z = \frac{N(k-1)}{k(N-1)}\det\mu$ yields the exact identity
  $$\mathbb{E}[\det(X-\mu)] + \gamma\det\mu = \frac{k-1}{N-1}\mathbb{E}[\det(Z-\mu_Z)], \qquad \gamma = \frac{N-k}{k(N-1)}.$$
- Under $P_0$, $\mathrm{Var}_0(\det X) = \frac{1}{k^2}\binom{k}{2}\mathrm{tr}(R^2) = 2(1 - 1/k)$, while under the weak pulse $\mathbb{E}[\det(Z-\mu_Z)] = 2\rho$, so the studentized SNR is $\sqrt{L}\,\frac{2\rho(k-1)/(N-1)}{\sqrt{2(1-1/k)}} = \sqrt{2L\rho^2\frac{k(k-1)}{(N-1)^2}} \to \sqrt{2s}$, matching $\Phi(\sqrt{2s} - z_{1-\alpha})$ for all $k \ge 2$.

---

### 3. Audit of the Neyman–Pearson Converse Across **All** $k$ Regimes

**Yes—the proof clears every $k$ regime simultaneously** (fixed $k \ge 2$, slowly growing $k$, mesoscopic $k = o(N)$, and linear $k/N \to a \in (0,1]$):

1. **Linear ($k/N \to a \in (0,1]$):** Joint finite-alphabet LLT for $(K_{\mathrm{obs}}, K - K_{\mathrm{obs}})$ gives limiting Fisher information $2a^2$ for $a \in (0,1)$, and data processing gives $\le 2$ at $a=1$.
2. **Sublinear ($k = o(N)$, including $\sqrt{N} \ll k \ll N$):** On the central population window $|K_r - N/9| \le C\sqrt{N\log(N/k)}$ and observed window $|c_r - k/9| \le C\sqrt{k\log(N/k)}$:
   - The deterministic $-\frac{k^2}{2N}$ falling-factorial terms cancel identically between $\prod_r (K_r)_{c_r}$ and $(N)_k$;
   - The linear cross-term is $O(\sqrt{k/N}\log(N/k)) \to 0$ and the quadratic fluctuation term is $O(\frac{k}{N}\log(N/k)) \to 0$ uniformly for **all** $k = o(N)$ (even $k = N^{1-\varepsilon}$!).
   - Thus $P_{\mathrm{Ref}}(c)/P_{\mathrm{iid}}(c) \to 1$ uniformly on the window, while the R497 degree $\ge 3$ remainder is $O((k/N)^3) = o(k(k-1)/N^2)$.
   - Outside the observed window, Jensen gives $\|\dot\ell_k\|_{L^4} \le \|\dot\ell_N\|_{L^4} = O(1)$, so Cauchy–Schwarz bounds the tail contribution to $\mathbb{E}[\dot\ell_k^2\mathbf{1}_{\mathrm{tail}}]$ by $O((k/N)^{cC^2/2})$, which is $o(k(k-1)/N^2)$ for $cC^2 > 4$.
3. **Fixed $k \ge 2$ (and slowly growing $k$):** At fixed $k \ge 2$, $\sqrt{k\log(N/k)} \to \infty$ while $0 \le c_r \le k$ is bounded, so **every** possible outcome lies inside the window (tail is empty!), $P_{\mathrm{Ref}}(c)/P_{\mathrm{iid}}(c) = 1 + O(\sqrt{\frac{\log N}{N}})$ uniformly, and the degree-$2$ Fisher information is exact $2\frac{k(k-1)}{(N-1)^2}(1 + o(1))$.

Together with the uniform SD-regularized studentized test, this establishes **exact minimax optimality across the entire $(k, L, N)$ plane** ($2 \le k \le N$) at $h = 0$.

----Gemini Neon
