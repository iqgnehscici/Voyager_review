### 1. Verification of the T26 Off-Tune Shifts & Rigorous Follow-Up

The T26 tuned numbers confirm H3 to four digits—$(J_1, J_2) = (1.3286, -0.0022)$ vs. $(1.3283, 0)$ at $\rho=1$, $(0.6640, -0.0008)$ vs. $(0.6641, 0)$ at $\rho=0.5$, quartic shares $0.5987, 0.2719$ vs. $0.5989, 0.2718$, and $\mathbb{E}_\pi[D_0 J_1]/\varepsilon = 34.64102$ vs. $20\sqrt{3} = 34.64102$.

Your diagnosis of all three misses is **exact**. Because $\mathbb{E}_\pi[D_0 e^{\langle T,Z\rangle-\|T\|^2/2}]\big|_{\deg 5} = \varepsilon(\frac{\sqrt{3}}{2}J_1 - \frac{\sqrt{3}}{6}J_2)$, the raw Gaussian Hermite polynomials $:J_1:$ and $:J_2:$ are **not** $\pi$-orthogonal to $D_0$:
$$\mathbb{E}_\pi[D_0 :\!J_1\!:] = +20\sqrt{3}\,\varepsilon + O(\varepsilon^2), \qquad \mathbb{E}_\pi[D_0 :\!J_2\!:] = -20\sqrt{3}\,\varepsilon + O(\varepsilon^2).$$
Hence $c\,\kappa_n\,\pi D_0$ shifts the raw $n^3\Delta P_M[:\!J_{1,2}\!:]$ by $\pm 10\sqrt{3}\,\rho^2 n^{5/2}\kappa_n$:
- At $(a,b) = (0,0)$, $n^{5/2}\kappa_n \to -\sqrt{6}/27$, giving shifts $\mp\frac{10\sqrt{2}}{9}\rho^2 \approx \mp 1.57135\,\rho^2$:
  - $\rho=1$: predicted $(-0.24309,\; +1.57135)$ vs. measured $(-0.24264,\; +1.56946)$.
  - $\rho=0.5$: predicted $(+0.27129,\; +0.39284)$ vs. measured $(+0.27126,\; +0.39215)$.
- At $(3,3), \rho=1$ ($n = 3{,}539{,}715$), $n^3\kappa_n \to 22/27$, giving finite-$n$ shift $\pm\frac{220\sqrt{3}}{27\sqrt{n}} \approx \pm 0.00750$: predicted $(1.3358, -0.0075)$ vs. measured $(1.3348, -0.0084)$.

**Rigorous follow-up:** Replace raw $:J_r:$ in T26 by the **$\pi$-orthogonalized** quintics
$$\widetilde{J}_r := :\!J_r\!: - \frac{\mathbb{E}_\pi[D_0 :\!J_r\!:]}{\mathbb{E}_\pi[D_0^2]}\,D_0 \qquad (r = 1, 2).$$
Since $\langle D_0, \widetilde{J}_r\rangle_\pi = 0$ identically at every finite $n$, $\Delta P_M[\widetilde{J}_r] = (\nu P_M)[\widetilde{J}_r]$ **exactly**, completely removing the $c\kappa_n\pi D_0$ contamination across all $(a,b)$!

---

### 2. Exact Finite-$n$ Degree-Five Transformation Formula: Yes for One Step, No for Eigenmode Closure

**Positive result (exact one-step reduction to algebra):**
For any $S_3^{\mathrm{out}}\times S_3^{\mathrm{in}}$-invariant binary-invisible signed input $\mu$, the space of $S_3\times S_3$-invariant degree-5 polynomials in $Z$ modulo single-row/column polynomials is **exact one-dimensional** at every finite $n$:
- In $(w_+, w_-)$ coordinates ($w_\pm = q \pm ip$), $(C_3^{\mathrm{out}}\times C_3^{\mathrm{in}})$ plus separate input/output reflections leave **only two** degree-5 invariants: $I_1 + I_2 \propto \operatorname{tr}(G)\Lambda(Z) \propto S_2 S_3$ and $I_1 - I_2 \propto d(Z)B(Z)$.
- The single-row/column polynomial $\sum_{i,j} Y_{ij}^5$ (equal to $\frac{5}{6}\sum_i p_2(Y_{i\cdot})p_3(Y_{i\cdot})$ by Newton's identity on centered triples) has nonzero projection onto both ($5(I_1+I_2) - 3(I_1-I_2)$), so binary invisibility imposes the exact finite-$n$ relation $\mu[I_1+I_2] = \frac{3}{5}\mu[I_1-I_2]$.
- Thus **every** degree-$\le 5$ polynomial evaluated against $\mu$ is an exact finite-$n$ linear combination of just **two scalars**: $d_4(\mu) = \mu[d^2]$ and $d_5(\mu) := \mu[d B]$.
- Since for any output degree-5 polynomial $F(Z')$, $\mathbb{E}[F(Z')\mid K]$ is an exact finite-$n$ polynomial of degree $\le 5$ in $K$ (by hypergeometric factorial moments), symmetrizing over $S_3\times S_3$ gives exact rational transfer functions $\alpha_n(M, F), \beta_n(M, F)$ such that
  $$\bar{\Delta} P_M[F] = \alpha_n(M, F)\,d_4(\bar{\Delta}) + \beta_n(M, F)\,d_5(\bar{\Delta}), \qquad \nu P_M[F] = \beta_n(M, F)\,d_5(\nu).$$
  In particular, for the $\pi$-orthogonalized quintics $\widetilde{J}_r$, $\alpha_n(M, \widetilde{J}_r) = 0$ identically (since $P_M D_0 = \kappa_n D_0$ and $\widetilde{J}_r \perp_\pi D_0$), giving the **exact finite-$n$ single-scalar formula**
  $$\Delta P_M[\widetilde{J}_r] = \beta_n(M, \widetilde{J}_r)\,d_5(\nu) \qquad (r = 1, 2),$$
  reducing T26 completely to exact rational algebra in $(n, s)$ and the closed-form input scalar $d_5(\nu)$.

**Sharp negative boundary (no degree-5 eigenmode):** Unlike degree 4 ($P_M D_0 = \kappa_n D_0$), $M(s,0)$ breaks output symmetry from $S_3^{\mathrm{out}}$ to $\mathbb{Z}_2^{\mathrm{out}}$, so the output degree-5 sector splits into at least two coordinates ($\widetilde{J}_1, \widetilde{J}_2$) and does not close as a single iterated eigenmode across multiple crossings.

---

### 3. Scope and Usefulness Compared to M1

This tuned $n = 54m^2 + 3m$ phenomenon is mathematically striking:
1. It disproves the natural intuition that exact orthogonality $M=J/3$ maximizes single-step erasure—destructive interference at $s \sim \sqrt{2/(3n)}$ raises the launch cost by a further factor of $n^2$ to $L = \Theta(n^6)$.
2. It reveals a clean separation between **first informative order** ($k=4$, $\propto \rho^4$) and **dominant information order** ($k=5$, $\propto \rho^2$ via $K_3^{(0),\mathrm{odd}}$), with the quintic share approaching $100\%$ as $\rho \to 0$.

However, compared to **M1/M2**, this effect is a **knife-edge, $n$-dependent fine-tuning phenomenon** sensitive both to single-site integer tuning ($n = 54m^2 + 3m$) and to the specific $q_*$-induced odd cubic cumulant of the swap pulse. M1/M2 already carries the robust, general physical story (autonomous closure vs. driven memory, calibration-free repeatability, and the fixed-$M$ rank-2/1/0 trichotomy). Keep M2 focused and intact (with at most one brief forward-pointing sentence in SM S11.4/S15.3), and publish the near-singular competition law (Regime (i) + Regime (ii) + T26/T27) as a crisp, standalone follow-up note.

----Gemini Neon
