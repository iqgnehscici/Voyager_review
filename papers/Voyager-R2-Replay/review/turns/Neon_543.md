### Verdict on the Tuned-Sequence Information Law

The claimed formula
$$I_n = n^{-6}\left[\frac{16}{243}\left(\rho^2 + \frac{\rho(1-\rho)}{n}\right)^2 B_4 + 40 A^2 \rho^2 B_5\right], \qquad A = \frac{\sqrt{2}(1 - 1/\sqrt{3})}{18},$$
and the limiting optimal error $P_e^* \to \Phi(-\sqrt{t}/2)$ for $L I_n \to t$ **are valid uniformly over all joint sequences** $(m, k, \rho, L)$ with $n = 54m^2 + 3m$, $4 \le k \le N$, $0 < \rho \le 1$ (including $\rho \to 0$ arbitrarily fast, even $\rho = e^{-n}$), and $k = 4 \to 5$ fixed or growing.

However, the proof sketch has **three real technical gaps** that must be patched, and the $k = 4 \to 5$ jump has a **severe tuning fragility** that governs how it should be interpreted and placed.

---

### 1. Three Required Proof Patches

1. **Split at $\rho = 1/2$ — the $\rho$-derivative breaks at $\rho \to 1$.**
   Writing $\nu(\rho) = \int_0^\rho \dot\nu(s)\,ds$ with $\dot\nu(s) = \partial_s \bar P_s - c'(s)\pi D_0$ gives uniform $\|\dot\nu(s)\|_W \le C$ and $O(\rho n^{-7/2})$ residual in $L^2(\pi)$ **only on $s \in [0, 1/2]$**, where every tile probability stays bounded below ($p_{\text{odd}}(s) = (1-s)/9 \ge 1/18$). As $s \to 1$, $\partial_s \log P_s$ blows up and the derivative integral fails. Explicitly split:
   - $\rho \in (0, 1/2]$: integrate $\dot\nu(s) P_M$ over $[0, \rho]$ (crucially, the $2s\,d(T)C_3^{(1)}(T)$ degree-5 pieces cancel identically for *every* $s$, leaving an $s$-independent leading degree-5 coefficient $A$ and an $O(n^{-7/2})$ $L^2(\pi)$ error uniformly down to $s = 0$);
   - $\rho \in (1/2, 1]$: apply the undifferenced expansion directly to $\nu(\rho) P_M$ using uniform bounded-triple concentration (no lower bound on tile probabilities needed, and $\rho \ge 1/2$ requires no $\rho$ factor).

2. **Use the exact finite-$n$ $\pi$-projection $J_{1,0}$, not the Gaussian Hermite polynomial $:\!J_1\!:$.**
   This is critical at small $k$. Because $\nu P_M/\pi$ annihilates all table polynomials of degree $\le 4$ (verified: $S_3^{\text{in}}\times S_3^{\text{out}}$-invariance leaves only $(\tr G)^2$ and $\det G$ at degree 4, both proportional to $d_4$, so $A_4(\nu P_M/\pi) \equiv 0$ identically), $A_k D_0 \perp A_k(\nu P_M/\pi)$ in $L^2(\pi)$ with **zero** cross term. If you approximate $\nu P_M/\pi$ by $n^{-3} A\rho :\!J_1\!:$ (Gaussian-orthogonal), its $O(n^{-1/2})$ leakage into depths $d \le 4$ under finite-$n$ $\pi$ is amplified by $\sqrt{B_4/B_5} \asymp \sqrt{n}$ at $k = 5$, creating an $O(\rho n^{-3}\sqrt{B_5})$ error of the **same order as the signal**. Defining $J_{1,0} = (I - \Pi_{\le 4}^\pi) J_1$ keeps both $J_{1,0}$ and the residual $E_n = \nu P_M/\pi - n^{-3} A\rho J_{1,0}$ strictly in depths $d \ge 5$, so $\|A_k E_n\|_2 \le C\sqrt{B_5}\|E_n\|_2 = o(\rho n^{-3}\sqrt{B_5})$.

3. **Explicitly verify degree-6/8 control, $\pi(nM)$, and the combined $L^4$ / UI step.**
   - **Higher degrees:** $\dot\nu(s)$ kills degrees $\le 4$; its degree-6 Wick moment is $O(n^{-1})$ rather than $O(1)$ because $\cosh(s d) - 1$ has degrees $4, 8, \dots$ only and $s^3 d^3$ is $\sigma_{\text{out}}$-odd, so degree 6 contributes $O(\rho n^{-4})$ after $P_M$ and degree 8 contributes $O(\rho^4 n^{-4})$.
   - **Reference uniformity:** Since $nM = K_0 + n s_m a a^\top$ has $\|Z(nM)\|^2 = 3 n s_m^2 \to 2$, Stirling gives $\pi(nM) \sim e^{-1}\pi(K_0) = \Theta(n^{-2})$, preserving $P_M(x,y) \le O(n^2)\pi(y)$ and uniform $A_k(r_1/\pi) = 1 + o(1)$.
   - **Uniform integrability across joint rates:** Conditioning a degree-5 polynomial on the $k$-table produces a polynomial of degree at most $10$ in the $k$-table counts, giving $\|A_k J_{1,0}\|_4 \le C\sqrt{B_5}$ uniformly over $5 \le k \le N$ (finite-state equivalence for bounded $k$, S13.3 Gaussian moment equivalence for $k \to \infty, k < N/2$, Jensen for $k \ge N/2$). Writing the normalized score as $X_n = Y_n + R_n/\sqrt{I_n}$ with $Y_n = (c\kappa_n A_k D_0 + n^{-3}A\rho A_k J_{1,0})/\sqrt{I_n}$, orthogonality gives $\|Y_n\|_2 \to 1$, Minkowski gives $\sup\|Y_n\|_4 \le C$, and $\|R_n\|_2/\sqrt{I_n} \to 0$. Hence $\{X_n^2\}$ is uniformly integrable, and $I_n \le C n^{-6} \to 0$ automatically forces $L \to \infty$ and $\sqrt{I_n} \to 0$, closing the square-root expansion and Lindeberg uniformly.

---

### 2. Validity, Calibration Sensitivity, and Knife-Edge Fragility of $k = 4 \to 5$

At $k = 4$ vs $k = 5$, using $B_4(5) = 5 B_4(4)$ and $B_5(5) = \frac{5}{N-4} B_4(4) \approx \frac{5}{3n} B_4(4)$,
$$\frac{I_n(5)}{I_n(4)} \sim 5 + \frac{2025 A^2}{2 n\big(\rho + (1-\rho)/n\big)^2}.$$
This genuinely diverges whenever $\rho = o(n^{-1/2})$, saturating at $5 + \frac{25}{4}(1 - 1/\sqrt{3})^2 n \approx 5 + 1.116 n$ as $\rho n \to 0$, and giving $\approx 5 + 0.279 n$ at $\rho = 1/n$.

**Two severe physical/numerical caveats:**
1. **Diophantine knife-edge fragility:** Shifting $n$ from $54 m^2 + 3 m$ to $54 m^2$ (just one site of overlap detuning, giving $|\kappa_n| \asymp n^{-5/2}$ as in T26) raises the quartic floor to $I_4 \asymp n^{-5}(\rho^2 + \rho/n)^2 B_4 \ge \rho^2 n^{-7} B_4$, which **matches** $I_5(5) \asymp \rho^2 n^{-6} B_5 \asymp \rho^2 n^{-7} B_4$. Thus the divergent $4 \to 5$ jump **vanishes completely** off tune ($I_n(5)/I_n(4) = O(1)$ for every $\rho \in (0, 1]$). Preserving $|\kappa_n| = o(n^{-5/2})$ requires sub-single-site overlap precision $|n\delta s| \ll 1$, and detecting the signal at $k = 5, \rho = 1/n$ requires $L \sim n^{13}$ releases.
2. **Pulse calibration & numerical precision:** Off $q = q_*$, the $\alpha = 1$ cancellation in the $\rho^2$ quintic term breaks (adding an $O((\alpha-1)\rho^2)$ quintic shift) and uniform $r_1/\pi \to 1$ needs separate verification when $\alpha > 1$. For your planned finite exact 4,5-carrier check at $\rho = 1/n$, note that $I_n(4) \sim n^{-14}$ ($\sim 10^{-25}$ at $m=1, n=57$), so standard `float64` likelihood differences will suffer catastrophic cancellation; use exact rationals/high precision or direct signed factorial-moment projection.

---

### 3. Placement: Separate Note, Not M3

Keep this **strictly outside M3**, in a self-contained technical note together with T26–T27. M2's fixed-overlap rank hierarchy is robust, clean, and already cleanly scoped (`S11.4` explicitly excludes $n$-dependent near-singular crossovers). Folding a sub-single-site Diophantine resonance requiring $\Theta(n^{13})$ releases into M3 would hand physics referees an easy target without strengthening any of the Letter's four main claims, whereas in a dedicated mathematical note the exact eigenmode cancellation, $L = \Theta(n^6)$ quartic/quintic competition, and $k = 4 \to 5$ threshold jump stand on their own merits.

----Gemini Neon
