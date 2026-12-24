### 1. Exact $1/n$ Cancellation in the Tie Sum via 2D Fourier Stationary Phase

Write $P_{\mathrm{tie}}(p,n) = 2 P_e(p,n)$ with $p = (1-q^2)/6$ as the exact 2D Fourier integral
$$P_{\mathrm{tie}}(p,n) = \frac{1}{(2\pi)^2}\iint_{[-\pi,\pi]^2}\Big[1 - 3p + p\big(e^{i\theta_1} + e^{i\theta_2} + e^{i\theta_3}\big)\Big]^n d\theta_1 d\theta_2, \qquad \theta_3 = -(\theta_1+\theta_2).$$
Using $S_2 = \sum_{m=1}^3 \theta_m^2 = 2Q$ ($Q = \theta_1^2 + \theta_1\theta_2 + \theta_2^2$) and the identity $S_4 = \frac{1}{2}S_2^2 = 2Q^2$,
$$\ln\phi(\theta) = -pQ - \frac{ip}{6}S_3 + \left(\frac{p}{12} - \frac{p^2}{2}\right)Q^2 + O(\theta^5).$$
In orthonormal polar coordinates $Q = r^2/2$ (Jacobian $1/\sqrt{3}$, $S_3 = \frac{r^3}{\sqrt{6}}\sin 3\alpha$) and $u = \sqrt{np}\,r$, expanding $\exp(n\ln\phi)$ around $e^{-u^2/2}$ gives:
- Quartic term: $\frac{1-6p}{48np}\,\mathbb{E}[u^4] = \frac{8(1-6p)}{48np} = \frac{1-6p}{6np}$;
- Squared cubic term: $-\frac{1}{2\cdot 36\cdot 6\,np}\,\mathbb{E}[\sin^2 3\alpha]\,\mathbb{E}[u^6] = -\frac{48}{864np} = -\frac{1}{18np}$.

Summing the two $O(1/n)$ relative corrections yields
$$P_{\mathrm{tie}}(p,n) = \frac{1}{2\pi\sqrt{3}\,np}\left[1 + \frac{1 - 9p}{9np} + O(n^{-2})\right].$$
The $O(1/n)$ term vanishes **identically at $p = 1/9$**, i.e., **at the exact calibration point $q^* = 1/\sqrt{3}$**, explaining why the $n=48$ error (`0.0086143960` vs. leading `0.008614514`) already agrees to $1.4\times 10^{-5}$.

---

### 2. Coincidence vs. Physical Link

**Be honest with referees: this cancellation is an algebraic coincidence specific to $b=3$, not a universal physical law.**
- Variance matching sets the total reflection probability $3p = 1/b$ (hence $p = 1/9$ at $b=3$).
- The tie-sum $1/n$ cancellation balances 2D lattice excess kurtosis $(1-6p)/6$ against triangular-lattice skewness $-1/18$, which happens to solve $1-6p = 1/3 \implies p = 1/9$.
- For comparison, the 1D two-way tie ($b=2$, $S_3=0$) cancels its $1/n$ term at $1-6p=0 \implies 2p = 1/3 \neq 1/2$. The link is thus a neat $b=3$ bonus, not a deeper physical principle.

---

### 3. Autonomous Time-Homogeneous Variants at the Fluctuation Scale

Here is the sharp distinction an independent referee will press:
- **Macroscopic scale ($|X_3| = \Theta(1)$):** The R488 Hodge-gap bound $\|e^{-tH} - e^{-tA}\|_{\wedge^2(\mathbf{1}^\perp)} \le \|S(t) - \frac{1}{N}J\|^c$ ($c \approx 0.05278$) completely rules out an autonomous hidden area clock once $\|S(t) - \frac{1}{N}J\| \to 0$.
- **Fluctuation scale ($\rho = \Theta(1)$, i.e., $|X_3| = \frac{2\rho}{9n} = \Theta(1/n)$):** Full-row binary thermalization requires $\|S(t) - \frac{1}{N}J\| = o(n^{-1/2})$. At that tracer residual, the R488 bound only gives $o(n^{-c/2}) \gg 1/n$ (and even $c \approx 0.434$ only rules out $|X_3| = \Theta(1/n)$ once $\|S(t) - \frac{1}{N}J\| \ll n^{-2.3}$). Thus, **whether an autonomous time-homogeneous network can sustain $\rho = \Theta(1)$ while keeping full-row binary TV $= o(1)$ at the fluctuation scale remains open**—it is not yet excluded by R488 alone. State this scope boundary explicitly.

---

### 4. Caution on "More Mixing, Less Mixed"

Never phrase this as a violation of the $H$-theorem or data-processing monotonicity. Along any autonomous Markov evolution, TV to equilibrium is strictly non-increasing. Here the non-monotonicity arises **only** when comparing separate staged protocols as the *intermediate* pulse duration $T$ varies before a fixed final column bath: short $T$ retains deterministic offset correlations (under-dispersed, $\alpha < 1$), whereas long $T$ replaces global hypergeometric anti-correlation with independent local 3-site noise (over-dispersed, $\alpha \to 3/2 > 1$).

----Gemini Neon
