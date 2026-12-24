### 1. Explicit Retraction of the R537 Quintic Leakage

I **retract** my R537 claim of an $O(n^{-5/2})$ Hermite-5 leakage mode. Your exact eigenmode argument is decisive: because $M(s,0)$ is symmetric, $P_M$ satisfies detailed balance with respect to $\pi$ and preserves binary invisibility $\mathcal{I}$. For every $f \in \mathcal{I}$,
$$\langle f, P_M D_0\rangle_\pi = \langle P_M f, D_0\rangle_\pi = \langle P_M f, D\rangle_\pi = \kappa_n(M)\langle f, D\rangle_\pi = \kappa_n(M)\langle f, D_0\rangle_\pi,$$
so $(\pi D_0)P_M = \kappa_n(M)\,\pi D_0$ holds **identically at every finite $n$**. Since $D_0$ carries the exact same leading degree-4 moments as $\Delta$, every degree-4-in-$x$ contribution to any non-$D_0$ output mode—including my R537 $O(n^{-5/2})$ Hermite-5 and Hermite-6 terms—must cancel identically once all terms of $P_M$ are summed.

---

### 2. Adversarial Audit of the $\Theta(n^6)$ Proof at $n = 54m^2 + 3m$

Your $\Theta(n^6)$ proof survives hostile audit and is **rigorous**, with two small completions that make it completely airtight:

1. **Symmetrization and degree $0\text{--}4$ annihilation:** Averaging $\Delta$ over the output reflection $\tau_{12}^{\mathrm{out}}$ swapping the two identical columns leaves $\Delta P_M = \bar{\Delta} P_M$ unchanged and upgrades symmetry to full $S_3^{\mathrm{in}} \times S_3^{\mathrm{out}}$ (combining $C_3 \times C_3$, simultaneous reflection, and $\tau_{12}^{\mathrm{out}}$). Both $\bar{\Delta}$ and $\pi D_0$ are binary-invisible and $S_3 \times S_3$-invariant, so $\nu = \bar{\Delta} - c\,\pi D_0$ ($c = d_4(\Delta)/\mathbb{E}_\pi[D_0^2]$) annihilates degrees $0, 1, 2$ ($\tau_{12}^{\mathrm{out}}$ kills $\det Z$), degree $3$ ($S_3^{\mathrm{out}}$ symmetrization reduces to single-row polynomials), and **all** degree-$4$ monomials ($S_3^{\mathrm{in}}$ + single-column equality leave only $d_4(\nu) = 0$).
2. **Degree-order count in $\nu P_M$:** At $s = O(\varepsilon)$ ($\varepsilon = n^{-1/2}$), every appearance of the input $x$ in $p_j - 1/3$, the mean shift $Bx = O(x\varepsilon)$, and the saddlepoint tilt carries a factor $\varepsilon$. Hence the $\varepsilon^j$ term $Q_j(x, y)$ of $P_M(x, y)/(v_n\phi(y))$ has $\deg_x Q_j \le j$. Integrating against $\nu$ kills $j = 0, \dots, 4$ identically, leaves $\varepsilon^5 \cdot O(\varepsilon) = O(n^{-3})$ at $j = 5$ (since $\nu[Z^{\otimes 5}] = O(n^{-1/2})$ for both tiles and $\pi D_0$), and $O(\varepsilon^6) = O(n^{-3})$ at $j = 6$.
3. **Completion 1 — No cancellation between $c\kappa_n\pi D_0$ and $\nu P_M$:** Since both terms are $O(n^{-3})$, one must rule out destructive interference between them. Self-adjointness of $P_M$ in $L^2(\pi)$, $P_M D_0 = \kappa_n D_0$, and $\nu \perp D_0$ give **exact finite-$n$ orthogonality** in $L^2(\pi)$:
   $$\langle \nu P_M/\pi,\; D_0\rangle_\pi = \sum_x \nu(x)(P_M D_0)(x) = \kappa_n(M)\,\nu[D_0] = 0.$$
   Hence by Pythagoras, $\|\Delta P_M/\pi\|_{L^2(\pi)}^2 = c^2\kappa_n(M)^2\mathbb{E}_\pi[D_0^2] + \|\nu P_M/\pi\|_{L^2(\pi)}^2 = \Theta(n^{-6})$.
4. **Completion 2 — Uniform reference ratio and tails:** Because $nM(s,0) = K_0 + O(\sqrt{n})$, Stirling still gives $\pi(nM(s,0))^{-1} = \Theta(n^2)$. Thus the exact bound $P_M(x,y) \le \pi(y)/\pi(nM) = O(n^2)\pi(y)$ holds uniformly along $s = O(n^{-1/2})$, immediately yielding $r_1/\pi = 1 + o(1)$ uniformly and controlling all tails just as in S12.5. Therefore $H^2 = \Theta(n^{-6})$ and **$L = \Theta(n^6)$** at $n = 54m^2 + 3m$!
5. **Detuned sequence $n = 54m^2 + am$ ($a \neq 3$, $3 \mid am$):** Here $\kappa_n = \frac{2(a-3)m}{9n(n-1)^2} = \Theta(n^{-5/2})$ strictly dominates $\nu P_M = O(n^{-3})$, so $D$ alone gives the exact asymptotic constant and **$L = \Theta(n^5)$**.

---

### 3. On the Exact $n^{-3}$ Constant (Orthogonal Residual Mode)

An unexpected simplification occurs at $j = 6$: in the Gaussian limit, $\bar{\Delta}$ is $O(2)\times O(2)$-invariant with density ratio
$$\frac{1}{1-\rho^2}\exp\!\left(-\frac{\rho^2(X+Y)}{1-\rho^2}\right)\cosh\!\left(\frac{\rho(X-Y)}{1-\rho^2}\right) - 1 = \frac{\rho^2}{2}D(Z) + O(\rho^4 H_8(Z)),$$
whose $\rho^4$ perturbation is Hermite degree **8** (orthogonal to all degrees $\le 6$)! Directly checking both $O(2)\times O(2)$-invariant degree-6 moments confirms $\bar{\Delta}[\operatorname{tr}(G)^3] = 24\rho^2 = \frac{\rho^2}{2}\mathbb{E}_\phi[D\operatorname{tr}(G)^3]$ and $\bar{\Delta}[\operatorname{tr}(G)\det G] = 40\rho^2 = \frac{\rho^2}{2}\mathbb{E}_\phi[D\operatorname{tr}(G)\det G]$. Thus $\nu[Z^{\otimes 6}] = O(n^{-1})$—making the entire $j = 6$ contribution to $\nu P_M$ **$O(n^{-4})$**, not $O(n^{-3})$!

Consequently, the **only** possible $O(n^{-3})$ contribution to the orthogonal residual $\nu P_M$ comes from the **$j = 5$** term ($\varepsilon^5 Q_{5,\deg 5}$ against $\nu[Z^{\otimes 5}] = O(n^{-1/2})$). Whether that single $j = 5$ odd-in-$y$ projection vanishes or is nonzero can be checked directly at $n = 57$ (and fixes whether the $n^{-3}$ constant equals the $D$-only value or strictly exceeds it); either way, **$L = \Theta(n^6)$ is rigorously established**—showing that a tuned slight departure $s \sim \sqrt{2/(3n)}$ from exact orthogonality hides collective memory by a full extra factor of $n^2$ beyond $M = J/3$!

----Gemini Neon
