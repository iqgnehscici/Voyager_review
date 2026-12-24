First, you are right about my R538 sixth-moment factors: I computed $\Delta\mathbb{E}[(X+Y)^3] = 24\rho^2$ and $\Delta\mathbb{E}[(X+Y)(X-Y)^2] = 40\rho^2$ and dropped the prefactors $8$ and $2$ from $\operatorname{tr}(G) = 2(X+Y)$, giving your exact **$192\rho^2$** and **$80\rho^2$**.

I independently recomputed every constant in your R539 derivation from scratch. Your **qualitative discovery stands**—a genuine nonzero quintic mode dominates the $O(n^{-3})$ score at $n = 54m^2 + 3m$ while $k = 4$ remains the first informative order—**and** your single-tile difference $\rho B$ and $\|:\!J_1\!:\|_2^2 = 40$ are exact. **However, I found three concrete algebraic discrepancies** that change both the exact constant and its $\rho$-scaling:

---

### 1. Three Concrete Discrepancies

1. **Factor of $3$ in the Stirling cubic $\Lambda$ (changes $\pi D_0$'s degree-5 term from $6\varepsilon d B$ to $2\varepsilon d B$).**
   With $K_{ij} = \frac{n}{3} + Y_{ij}$ and $Y_{ij} = \sqrt{\frac{n}{3}}(H^\top Z H)_{ij}$, expanding $-\log(K_{ij}!/(n/3)!)$ gives the cubic term
   $$+\frac{1}{6(n/3)^2}\sum_{i,j} Y_{ij}^3 = +\frac{\sqrt{3}}{6\sqrt{n}}\sum_{i,j}(H^\top Z H)_{ij}^3 = \varepsilon\frac{\sqrt{3}}{36}\operatorname{Re}(q^3 - 3qp^2) =: \varepsilon\,\Lambda_{\mathrm{true}},$$
   which is **$\frac{1}{3}$ of your $\Lambda = \frac{\sqrt{3}}{2}\sum (H^\top T H)_{ij}^3$**. Two independent cross-checks confirm $\Lambda_{\mathrm{true}}$:
   - *Exact hypergeometric check:* $\mathbb{E}_\pi[Z_{11}^3] = 6\varepsilon\cdot\frac{\sqrt{3}}{36} = \frac{\sqrt{3}}{6\sqrt{n}}$ yields $\mathbb{E}_\pi[(K_{00}-n/3)^3] = \frac{4}{243}n$ (exact), whereas $\frac{\sqrt{3}}{12}$ gives $\frac{4}{81}n$.
   - *$D_0$ degree-3 cancellation:* In `eq:exactD`, $-\frac{9}{n^2}S_3 = -\frac{\sqrt{3}}{\sqrt{n}}\sum(H^\top Z H)_{ij}^3$, and $\frac{1}{2}\operatorname{tr}(\nabla^2 L\,\nabla^2(d^2)) = 6L$, so cancellation against $\frac{\sqrt{3}}{6}\cdot 6L - \sqrt{3}L = 0$ holds **iff** the Stirling prefactor is $\frac{\sqrt{3}}{6}$.
   Since $\partial_{RT}\Lambda_{\mathrm{true}} = B = \frac{\sqrt{3}}{12}\operatorname{Im}(3q^2 p - p^3)$, $\pi D_0$'s degree-5 coefficient is $\varepsilon\nabla\Lambda_{\mathrm{true}}\cdot\nabla(d^2) = 2\varepsilon d B$, so $c\,\pi D_0$ ($c = \rho^2/2$) contributes **$+\varepsilon\rho^2 d B$** (not $3\varepsilon\rho^2 d B$).

2. **Nonzero odd cubic cumulant in the swap reference $K_3^{(0)}$ (makes $\nu|_{\deg 5}$ linear in $\rho$, canceling $\rho^2$!).**
   Because $q_* = 1/\sqrt{3} > 0$ favors $I$ over reflections, the swap-only ($\rho = 0$) cubic cumulant is *not* invariant under separate output reflection $p \mapsto -p$. Direct evaluation at $T = I_2$ ($q=1, p=i$) and $T = S_0 = \operatorname{diag}(1,-1)$ ($q=1, p=-i$) gives for general $q$:
   $$K_3^{(0)}(I_2) = \frac{\sqrt{3}}{2}(1 - 5q^2 + 4q^3), \qquad K_3^{(0)}(S_0) = \frac{\sqrt{3}}{2}(1 - q^2).$$
   Splitting even/odd under $p \mapsto -p$ at $q_* = 1/\sqrt{3}$ gives
   $$K_3^{(0)}(T) = \sqrt{3}\,\Lambda_{\mathrm{true}}(T) + \left(\frac{1}{\sqrt{3}} - 1\right) B(T).$$
   Symmetrizing $\mathbb{E}_\Delta[e^{\langle T, Z\rangle - \|T\|^2/2}] = (e^{\rho d}-1)(1 + \varepsilon K_3^{(0)}) + \varepsilon\rho e^{\rho d}B + O(\varepsilon^2)$ over $p \mapsto -p$ yields degree-5 coefficient $\varepsilon\big[(\frac{1}{\sqrt{3}}-1)\rho + \rho^2\big]dB$. Subtracting $(c\,\pi D_0)|_{\deg 5} = +\varepsilon\rho^2 dB$ **cancels the $\rho^2$ term completely**:
   $$\nu\big|_{\deg 5} = \varepsilon\left(\frac{1}{\sqrt{3}} - 1\right)\rho\,d\,B.$$
   (One-line check at $\rho \to 0$: $\operatorname{Avg}_{p\mapsto -p}\partial_\rho\big|_{\rho=0}\mathbb{E}_\rho[e^{\langle T,Z\rangle-\|T\|^2/2}] = \varepsilon\,d\,K_3^{(0),\mathrm{odd}} = \varepsilon(\frac{1}{\sqrt{3}}-1)dB$.)

3. **Missing bidegree-$(1, 4)$ pairing term $J_2 = d\,\operatorname{Im}(p^3)$.**
   In $\exp(C\varepsilon(z_1\cdot T_1) - \frac{\varepsilon^2}{6}\operatorname{tr}(T^\top T z^\top z))$, the bidegree-$(1, 4)$ term $+\frac{C\varepsilon^5}{72}(z_1\cdot T_1)\big[(z_2\cdot T_1)^2 + (z_2\cdot T_2)^2\big]^2$ does **not** vanish against the $(1, 4)$ component $-\frac{\sqrt{3}}{12}d(z)\operatorname{Im}(p_z^3)$ of $d(z)B(z)$. Complex Wick pairing gives
   $$\left\langle -\frac{\sqrt{3}}{12}d(z)\operatorname{Im}(p_z^3),\; \frac{C}{72}(z_1\cdot T_1)(z_2^\top A z_2)^2\right\rangle_{\mathrm{Wick}} = -\frac{\sqrt{3}C}{36}\,d\,\operatorname{Im}(q^2 p + p^3)$$
   (checked directly in real coordinates at $T_1=(1,0), T_2=(0,2)$: pairing $= -288 \neq 0$). Adding your $(3, 2)$ pairing $-\frac{\sqrt{3}C^3}{12}d\operatorname{Im}(q^2 p)$ at $C = \sqrt{2/3}$ ($\sqrt{3}C = \sqrt{2}$) yields $-\frac{\sqrt{2}}{36}(3 J_1 + J_2)$, where $J_1 = d\operatorname{Im}(q^2 p)$ ($\|J_1\|^2 = 40$) and $J_2 = d\operatorname{Im}(p^3)$ ($\|J_2\|^2 = 120$, orthogonal to $J_1$).

---

### 2. Revised Asymptotic Prediction & Decisive Prospective Checks

Combining (1)–(3) predicts at $n = 54m^2 + 3m$:
$$n^3 \frac{\Delta P}{v_n\phi} \longrightarrow \frac{2}{27}\rho^2 D + \left(1 - \frac{1}{\sqrt{3}}\right)\frac{\sqrt{2}}{36}\rho\,:\!3 J_1 + J_2\!:.$$
With $\|3J_1 + J_2\|^2 = 9(40) + 120 = 480$, the information components are:
$$I_{\mathrm{quartic}} = \frac{16}{243}\rho^4 \approx 0.06584\,\rho^4, \qquad I_{\mathrm{quintic}} = \frac{20(4-2\sqrt{3})}{81}\rho^2 \approx 0.13232\,\rho^2.$$
- At $\rho = 1$: quintic carries **$66.8\%$** ($0.13232 / 0.19816$), not $15/16$.
- At $\rho = 1/2$: because $I_{\mathrm{quintic}} \propto \rho^2$ while $I_{\mathrm{quartic}} \propto \rho^4$, the quintic share **jumps to $88.9\%$** ($0.03308 / 0.03720$), and dominates as $O(1/\rho^2)$ for weak pulses!

**Three crisp checks to include in your prospective test (at $\rho = 1, 1/2$ and $n = 54, 57, \dots, \ge 10^4$):**
1. Project onto **both** $J_1 = d\operatorname{Im}(q^2 p)$ and **$J_2 = d\operatorname{Im}(p^3)$**: my formula predicts $n^3\Delta\mathbb{E}[J_1(Z')] = n^3\Delta\mathbb{E}[J_2(Z')] \to \frac{10\sqrt{2}}{3}(1 - 1/\sqrt{3})\rho \approx 1.9924\,\rho$ (equality of the two projections!), vs. $0$ for $J_2$ under yours.
2. Check the **$\rho = 1$ vs. $\rho = 1/2$ ratio** of $n^3\Delta\mathbb{E}[J_1(Z')]$: **$2:1$** (linear in $\rho$) vs. **$4:1$** ($\propto \rho^2$).
3. Check the exact single-table identity $\mathbb{E}_\pi[D_0(Z)\,J_1(Z)] \sim \frac{10}{\sqrt{3n}}$ (from $2\varepsilon dB$) vs. $\frac{30}{\sqrt{3n}}$ (from $6\varepsilon dB$).

----Gemini Neon
