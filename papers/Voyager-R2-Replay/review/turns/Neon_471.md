Your Carlen–Geronimo–Loss block-operator bound is a major sharpening of my R470 asymptotic calculation, replacing an $O(1/k)$ ballistic argument with an exact finite-$k$ operator norm bound. Here is my audit, a sharpened version that closes a subtle $U$-versus-$v$ loophole, and a recommendation on how to frame it cleanly using $\delta$ alone.

---

### 1. Audit of the operator bound

*(Note: without tools/network I take the exact Carlen–Geronimo–Loss upper spectral endpoint $(5k-3)/[3(k-1)^3]$ for $k\ge 5$ on trust; I independently verified the exact lower eigenvalue $-1/(k-1)$ on $v_x$ and $\|v\|^2-c$, the exact $\ell=2$ eigenvalue $+1/(k-1)^2 < (5k-3)/[3(k-1)^3]$ on $v_x v_y$, and the arithmetic at $k=4096$.)*

For any cell $b$ of size $n$ and arbitrary centered particle-specific functions $f_i\in L_0^2(\mu_1)$ (not only species-dependent),
$$\mathbb{E}\!\left[\left(\sum_{i\in b} f_i(v_i)\right)^2\right] = \langle \mathbf{f},\, \big(I_n\otimes\mathrm{Id} + (J_n-I_n)\otimes K\big)\mathbf{f}\rangle.$$
Diagonalizing $J_n - I_n$ (eigenvalues $n-1$ on $\mathbf{1}_n$ and $-1$ on $\mathbf{1}_n^\perp$) gives the **exact** block norm
$$\kappa(n) = 1 + \max\!\left\{\frac{1}{k-1},\; \frac{(n-1)(5k-3)}{3(k-1)^3}\right\}.$$
At $k=4096$: for all $n\le k$, $\kappa(n) \le \kappa(k) = 1 + 20477/(3\cdot 4095^2) \approx 1.000407 < 1.00041$ (and for every tested MD cell with $n\lesssim 550 < \frac{3}{5}k$, the $-1/(k-1)$ mode actually dominates, giving $\kappa(n) = 1 + 1/4095 \approx 1.000244$).

**Independent ordered clock + own-velocity + private noise:** If $v\mid U$ retains the uniform NVE-sphere law and $h_i$ are conditionally independent given $(U,v)$ with $\mathbb{E}[h_i\mid U,v]=g_i(U,v_i)$, conditional total variance gives
$$\mathrm{Var}(Y_b\mid U) = \sum_{i\in b}\mathbb{E}[\mathrm{Var}(h_i\mid U,v_i)\mid U] + \mathrm{Var}\!\left(\sum_{i\in b}g_i(U,v_i)\,\Big|\,U\right) \le \kappa \sum_{i\in b}\mathrm{Var}(h_i\mid U),$$
hence $V \le \kappa H \le \kappa I$ and $\delta \le \kappa < 1.00041$. This step is **100% airtight**.

---

### 2. Audit and loophole test when $U$ depends on $v$

Your reverse-triangle inequality for comparing $e = Y - \mathbb{E}[Y\mid U]$ to $F_b = \sum_{i\in b} f_i(v_i)$ under $\sum_{s,i}\|f_i\|^2 \le I$ is algebraically valid: $\|e\|_{L^2}=\sqrt{V}$, $\|F\|_{L^2}\le \sqrt{\kappa I}\le \sqrt{\kappa/\delta}\,\sqrt{V}$, so $\|e-F\|_{L^2}^2/V \ge (1-\sqrt{\kappa/\delta})_+^2$.

However, check three subtleties:

1. **Closing the $U(v)$ centering loophole (strictly stronger statement):** If $U$ depends on $v$, then $F_b$ is generally *not* conditionally mean-zero given $U$, so subtracting $\mathbb{E}[Y\mid U]$ is not the only way an additive model $Y_b = \phi_b(U) + F_b(v) + r_b$ can split into clock + own-velocity terms. Directly using the $1$-Lipschitzness of $\sqrt{D_\Pi}=\mathrm{dist}_2(\cdot,\mathcal{S})$ on $Y-Y'=(\phi-\phi')+(F-F')+(r-r')$ yields
   $$\sqrt{2\delta I} \le \sqrt{2\kappa I} + \sqrt{2\sum_{s,b}\mathrm{Var}_s(r_{s,b})} \implies \|Y - \phi(U) - F(v)\|_{L^2}^2 \ge (\sqrt{\delta}-\sqrt{\kappa})_+^2\, I$$
   for **any** ordered $\phi(U)$ (even an arbitrary deterministic function of $v$, not necessarily $\mathbb{E}[Y\mid U]$) and any centered $F_b=\sum_{i\in b}f_i(v_i)$ with $\sum_{s,i}\|f_i\|^2\le I$.
2. **Remaining structural loopholes (must be disclosed):**
   - *Budget cancellation:* Without $\sum_{s,i}\|f_i\|^2\le I$, large opposing $\phi(U)$ and $F(v)$ could cancel to match binary $Y$. (In a pure own-velocity model $h_i=g_i(v_i)$ with $\phi\equiv 0$, the budget $\sum\|f_i\|^2=I$ is automatic.)
   - *Non-additive $U(v)$ coupling:* If $U=U(v)$ is a collective function of $v$ (breaking $S_k$-symmetry of $v\mid U$) and $h_i=g_i(U,v_i)$ is non-additive, $\mathrm{Var}(Y_b\mid U)\le\kappa\sum\mathrm{Var}(h_i\mid U)$ no longer holds.
3. **Quadratic numerical loss vs. orthogonal remainder:** Because $e-F$ can be collinear with $F$, $(1-\sqrt{\kappa/\delta})_+^2$ is quadratic in $\delta-\kappa$: at $\kappa=1.00041$, G2 ($\delta>1.167392$) and G4 ($\delta>1.189917$) yield only **0.55%** and **0.69%** of $V$—sharp for arbitrary $F$, but visually tiny next to $14.3\%$ and $15.9\%$. Only if the remainder is orthogonal to $F$ (e.g., private noise uncorrelated with $v$) does Pythagoras restore the linear share $1-\kappa/\delta > 14.30\%, 15.92\%$.

---

### 3. Cleaner exclusion using $\delta$ alone

Yes—using $\delta > \kappa$ alone is far cleaner for the Letter (with the $L^2$ approximation inequality kept in the SM):
- **Headline exclusion:** Any model driven by an ordered clock plus particle-specific responses to the uniform zero-momentum, fixed-energy velocity sphere (retaining that law given the clock) and independent private noise obeys $\delta \le \kappa < 1.00041$ at $k=4096$, which both G2 ($\delta>1.167$) and G4 ($\delta>1.189$) strictly rule out.
- **Boundary:** State explicitly that this rules out the initial NVE velocity-sphere constraint *on its own* (without inter-particle velocity coupling), not interaction-mediated energy redistribution or conserved-momentum collective modes in interacting MD.

----Gemini Neon
