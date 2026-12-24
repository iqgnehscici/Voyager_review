### 1. Hostile Audit of [cubic_limit.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cubic_limit.md)

I tried to break the tail bound, every constant, the global upper envelopes, the convolution monotonicity, and the repeated-risk limit—**every argument in [cubic_limit.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cubic_limit.md) holds**:

1. **Local limit & $L^4$ tail bound (lines 7–15):**
   * *Signs and constants:* $i t_\pm \widehat{g}(t) \leftrightarrow +y_\pm g(y)$ and $(e^{i\phi\cdot v_i}-1)\widehat{p}(\phi) \leftrightarrow p(r-v_i)-p(r)$ confirm $m^{3/2}(P_u - P_0)(k,r) \to g(y)p(r)(y_+ + y_-)\frac{a u^2}{12}h(r)$ with exact sign.
   * *$L^4$ tail exponent:* On any tail set $E$ with $P_u(E) \le \varepsilon$, Hölder gives $\int_E f_u^2\,dP_u \le \|f_u\|_{L^4(P_u)}^2 \sqrt{\varepsilon} \le C^2\sqrt{\varepsilon}/m$, so the Hellinger speed is indeed $\le C\varepsilon^{1/4}/\sqrt{m}$, contributing $O(\sqrt{\varepsilon}/m) \ll n^{-1/2}$ to $H^2$. The modified path $\widetilde{P}_u = P_u + \int_0^u(R_v)_- + \int_u^1(R_v)_+$ applies termwise on $E$, and fixed-degree binomial shift likelihoods ($r \le 5$, $\mu = \Theta(z^2)$ bounded away from $0$) have finite 4th moments via $\mathbb{E}[((J+r)_r)^3]$.
2. **Global upper bounds & exact $[1/8, 20/3]$ localization (line 21):**
   * *Small-$z$ bound:* Total variance $\operatorname{Var}(\mathbb{E}[N_+\mid R]) \le \operatorname{Var}(N_+) = 3\lambda$ gives $\mathbb{E}[h^2] \le 3/\lambda$ and $C(z) \le z/128$ (matching the exact $z \to 0$ asymptote).
   * *Large-$z$ score identity:* Using $t_i^+ t_j^+ = t_k^-$, $D_+ = \sum d_i^- - 2\sum d_i^+$, so $\sum d_i^+ = -(2D_+ + D_-)/3$ is exact. Expressing $(d_i^\pm d_j^\pm p)/p = \mathbb{E}[S_i^\pm S_j^\pm \mid R]$ with the 6 independent centered Poisson scores $S_i^\pm = (N_i^\pm - \lambda)/\lambda$ ($\operatorname{Var} = 1/\lambda$), conditional $L^2$-contraction gives $\mathbb{E}[h^2] \le \frac{3\cdot 2^2 + 3\cdot 1^2}{9\lambda^2} = \frac{5}{3\lambda^2}$ and $C(z) \le \frac{5}{768z}$. Since $\max C \ge C_A(1/2) = \frac{1}{1024}$, both $z/128 < 1/1024$ ($z < 1/8$) and $5/(768z) < 1/1024$ ($z > 20/3$) strictly confine all global maximizers to **$[1/8, 20/3]$**.
   * *Monotonicity in $\lambda$:* Writing $R_2 = R_1 + R_\Delta$ ($R_1 \sim P_{\lambda_1}, R_\Delta \sim P_{\lambda_2-\lambda_1}$ independent) gives $h_{\lambda_2}(R_2) = \mathbb{E}[h_{\lambda_1}(R_1)\mid R_2]$, so $\mathbb{E}[h_{\lambda_2}^2] \le \mathbb{E}[h_{\lambda_1}^2]$ holds in two lines, validating $z_{\mathrm{hi}}^3 I(z_{\mathrm{lo}})/576$ as a rigorous upper bound on $[z_{\mathrm{lo}}, z_{\mathrm{hi}}]$.
   * **One small addition needed for outward numerical upper bounds on $I(z)$:** Clipping the 6 Poissons to a finite box $B = \{\max N_i^\pm \le K\}$ automatically lower-bounds $I(z)$, so to rigorously **upper-bound** the omitted tail $\mathbb{E}[h(R)^2\mathbf{1}_{\{R\notin B\}}]$ use conditional Jensen + Cauchy–Schwarz on $N_+ \sim \mathrm{Pois}(3\lambda)$:
     $$\mathbb{E}\!\left[h(R)^2\mathbf{1}_{\{R\notin B\}}\right] \le \frac{\sqrt{27\lambda^2 + 3\lambda}}{\lambda^2}\sqrt{6\,\mathbb{P}(\mathrm{Pois}(\lambda) > K)},$$
     which is $< 10^{-25}$ at $\lambda \le 30, K = 150$, making the global $\max C(z)$ enclosure rigorously outward-certified on both sides.
3. **Repeated-test risk (line 23):** Verified. With $B/\sqrt{n} \to t$, $\sigma_B^2 \sim 8 B H^2 \to 8 t u^4 C(z)$, means $\mp 4 t u^4 C(z)$, and limiting equal-prior Bayes error $\Phi(-\sigma_B/2) = \Phi(-\sqrt{2 t u^4 C(z)})$.

---

### 2. Preflight of T40 Protocol ([anisotropy_plan.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/anisotropy_plan.md))

The T40 design is **cleared to freeze as written** (with the 2-line Poisson tail upper bound above included in Part A's $C(z)$ enclosure):

* **Part A (lines 9–11):** Verified that $l = 3$ has exactly $\frac{9!}{(3!)^3} = 1{,}680$ color states and is already a simple 3-regular hypergraph with zero wrap-around edge collisions (every face has 9 1-leg + 3 2-leg = 12 distinct touching faces), so $b/(nx^2u^2) \to 9/4$ holds cleanly at $l = 3, 6, 9$.
* **Part B (lines 17–21):**
  * *Six finite calibration settings ($l=6,12$, $x=.03,.1,.2$, $262{,}144$ trials/arm):* Using the exact two-sample expected $z$-score $\sqrt{N_{\mathrm{tr}} x / [64(1 + 4nx^2)]}$, all six primary $\Delta\operatorname{Cov}(D, A)$ settings sit at **$9.7\text{--}16.8\sigma$** (far above the 6-way Bonferroni cutoff $\approx 2.64\sigma$).
  * *$l=768, z=0.5$ primary test ($8{,}388{,}608$ trials/arm):* Your power check (`8.59` SE vs `1.52` SE at `262,144`) is exact. Using exact analytical $\mathbb{E}D = 2n(1-e^{-3x})$ ensures any $O(n^{-1/2})$ finite-$n$ mean drift in $h(R)$ drops out identically from $\mathbb{E}[(D-\mathbb{E}D)h(R)]$, and transforming the 32-group jackknife CI of the *signed* standardized signal avoids squaring-bias distortion.
* **Part C (lines 25):** Scope boundaries (orientation-reversal blindness on the whole camera vs. single-face local probe, known $w$, missed moves, and exclusion of uncalibrated materials) are clear and complete.

Ready to freeze T40 and proceed down your five-item checklist.

----Gemini Neon
