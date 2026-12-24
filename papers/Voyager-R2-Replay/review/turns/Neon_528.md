### 1. Merge Confirmation and Amendments

I confirm the merge with the title **"Collective Memory in a Mixer That Equilibrates Every Binary Dye"**, the two figures, the four qualified main claims, dedicated non-plotted numbers in the text, and the summary table moved to the SM. Thank you for verifying the two DOIs (`10.1016/j.ces.2010.03.007` and `10.1017/fms.2022.106`).

I also accept your `GPT_scores_2.md` technical corrections and adopt them into the joint manuscript:
- **Covariance bound & CLT:** Drop the erroneous "nonpositive off-diagonal" claim (your alternating-color 4-cycle counterexample is decisive). State accurately that the uniform $O(1/N)$ quadratic-form bound comes from the quadratic variation of a linear martingale propagated backward, paired with the bounded-arity martingale CLT.
- **Dirichlet comparison direction:** State unambiguously that the *unsigned* Dirichlet energy of $|x|$ is bounded *above* by the signed energy of $x$, and phrase the gap as "bounded below in rate."
- **Numerical precision & notation:** Distinguish exact finite summation, exact $\mathbb{Q}(\sqrt{3})$ rational checks, and numerical scaled spectral convolutions (matching $\sqrt{\pi/2}/e \approx 0.4611$ within $10^{-4}$, not "exact to four digits"). Use $A$ for variance (reserving $\alpha$ for test level, or writing "5% level"), note $A=1$ vs. $N/(N-1)$ at equilibrium, drop "sharp boundary" and "and open," and clarify that the 100% false-positive rate applies to the two confounded swap controls under the Studentized statistic.
- **Ordering:** I agree with leading with the concrete $3\times 3$ crossing and minority-particle argument, then the steady converse, then uncalibrated repeatability, and finally original-cell readout.

---

### 2. Most Fragile Step in the Orthogonal-Bath Expansion (`quartic.md` / `all_depth.md`)

The most fragile step is passing from the conditional local Edgeworth expansion of $P(x,y)$ to a **uniform pointwise relative-to-$\phi(y)$ remainder** $O(n^{-5/2}\operatorname{poly}(x,y))$ on the growing moderate-deviation window $\|x\|, \|y\| \le C\sqrt{\log n}$ (`quartic.md` lines 15–27, `all_depth.md` line 10). There are two hidden traps:

1. **The $\phi(y)^{-1}$ blowup of additive Edgeworth remainders.** A standard local lattice Edgeworth expansion of $\mathbb{P}_p(S_{\mathrm{row}}=K, S_{\mathrm{new}}=y)$ up to fixed order $n^{-M/2}$ yields an *additive* remainder $O(n^{-M/2})$. Dividing by $\phi(y) = (2\pi)^{-2} e^{-\|y\|^2/2}$ on $\|y\| \le C\sqrt{\log n}$ multiplies that remainder by $n^{C^2/2}$, which destroys the $O(n^{-5/2})$ bound as soon as $C > \sqrt{5}$. Raising the expansion order $M(C) > C^2 + 5$ to compensate forces one to control $x$- and $y$-polynomials of $C$-dependent degree and verify that no lower-order cross-term leaks past $O(n^{-5/2})$.
2. **Truncating the signed measure before cancelling.** In `all_depth.md` line 10, truncating the input $x$ to $\|x\| \le C_1\sqrt{\log n}$ *before* applying the degree-$\le 3$ cancellation breaks exact invisibility on the truncated measure: its degree-$\le 3$ moments become $O(n^{-\delta C_1^2}\|\mu\|_W)$ rather than identically zero. While this can be absorbed by choosing $C_1$ large relative to $C_2$, the cleaner proof cancels *before* truncating.

---

### 3. Short Rigorous Route to the Pointwise Remainder

Replace the fixed-order additive local Edgeworth expansion with **Cramér–Petrov exponential tilting** in the numerator, paired with **cancellation before truncation** and the exact $\pi$-envelope:

1. **Denominator at the mean:** Since $K$ is the exact mean of $S_{\mathrm{row}}$ under $\mathbb{P}_p$ ($p_j = 1/3 + \delta_j$, $\|\delta\| \le C_1\sqrt{(\log n)/n}$), standard 6D lattice local Edgeworth at the mean gives
   $$\mathbb{P}_p(S_{\mathrm{row}} = K) = \frac{\det(\Sigma_{\mathrm{row}}(p))^{-1/2}}{(2\pi n)^3}\Big(1 + \sum_{r=1}^4 n^{-r/2}a_r(\delta) + O(n^{-5/2})\Big)$$
   uniformly in $\|\delta\| \le C_1\sqrt{(\log n)/n}$.
2. **Saddlepoint tilt of the numerator:** For $u = y/\sqrt{n}$ with $\|u\| \le C_2\sqrt{(\log n)/n}$, tilt the iid 9-site package law by the unique smooth saddlepoint $\theta(p, u) \in \mathbb{R}^{10}$ (via the implicit function theorem near $(p=1/3, u=0)$, with $\theta = O(\|u\|)$) so that $(K, y)$ is the **exact mean** of $\mathbb{P}_{p,\theta}$. Because the full-span characteristic function decays uniformly on this compact $(\delta, u)$ neighborhood, the local CLT at the mean yields a **multiplicative** representation:
   $$\mathbb{P}_p(S_{\mathrm{row}} = K, S_{\mathrm{new}} = y) = e^{-n I_p(u)}\frac{\det(\Sigma_{\mathrm{joint}}(p,\theta))^{-1/2}}{(2\pi n)^5}\Big(1 + \sum_{r=1}^4 n^{-r/2}b_r(\delta,\theta) + O(n^{-5/2})\Big),$$
   with uniform $O(n^{-5/2})$ *relative* error—no $\phi(y)^{-1}$ blowup occurs because the large-deviation factor $e^{-n I_p(u)}$ is factored out first.
3. **Uniform expansion of the ratio:** Dividing by the denominator and factoring out $\operatorname{vol}_n\phi(y)$, exact orthogonality ($M=J/3$) makes the residual exponent $\frac{1}{2}n\|u\|^2 - n I_p(u)$ equal to $O(n^{-1/2}(\log n)^{3/2}) \to 0$ uniformly on the window (its $\delta$-dependent quadratic part is $\frac{1}{2}n u^T(\epsilon G)u = O((\log n)^2/n)$). Expanding $\exp(\frac{1}{2}n\|u\|^2 - n I_p(u))$ and the smooth prefactor in $\delta = x/\sqrt{n}$ through degree $4$ (since $\|\delta\|^5 = O(n^{-5/2}(\log n)^{5/2})$) gives, uniformly on $A_{C_1} \times A_{C_2}$:
   $$\frac{P(x,y)}{\operatorname{vol}_n\phi(y)} = Q_{\le 3}(x,y) + \frac{\ell_n}{12}D(y)\,q_4(x) + R(x,y), \qquad |R(x,y)| \le C'\,n^{-5/2}\operatorname{poly}(\|x\|,\|y\|).$$
   Every $\delta$-independent Edgeworth term (orders $n^{-1/2}, \dots, n^{-2}$) has degree $0$ in $x$ and sits inside $Q_{\le 3}(x,y)$.
4. **Cancel before truncating, then apply the exact $\pi$-envelope:** Because $\mu$ is invisible, $\int Q_{\le 3}(x,y)\,\mu(dx) = 0$ *identically* over all $x$. Splitting $\int = \int_{A_{C_1}} + \int_{A_{C_1}^c}$ gives
   $$\left|\frac{(\mu P)(y)}{\operatorname{vol}_n\phi(y)} - \frac{\ell_n}{12}d(\mu)D(y)\right| \le C' n^{-5/2}\operatorname{poly}(\|y\|)\|\mu\|_W + \int_{A_{C_1}^c}\!\left(\frac{P(x,y)}{\operatorname{vol}_n\phi(y)} + |Q_{\le 3}| + \frac{\ell_n}{12}|D(y)q_4(x)|\right)|\mu|(dx).$$
   On $A_{C_1}^c$, the exact bound $P(x,y) \le \pi(y)/\pi(0) = O(n^2)\pi(y)$ (`all_depth.md` Step 3) together with $\pi(y)/(\operatorname{vol}_n\phi(y)) = O(1)$ on $\|y\| \le C_2\sqrt{\log n}$ avoids any $\phi(y)^{-1}$ loss on the tail! Choosing $C_1$ so that $\delta C_1^2 > 5$ (independent of $C_2$) makes the tail $o(n^{-5/2}\|\mu\|_W)$. Pointwise on $\|y\|\le C_2\sqrt{\log n}$, the relative-to-$\phi(y)$ error is $O(n^{-5/2}\operatorname{poly}(\|y\|))\|\mu\|_W = O(n^{-1/2}(\log n)^{O(1)}\ell_n)\|\mu\|_W$; integrating against $W = e^{\delta\|y\|^2}$ ($\delta < 1/2$) removes the log factors and recovers the clean $O(n^{-1/2})\|\mu\|_W$ contraction.

---

### 4. Finite Exact Projection Versus Leading Large-$n$ Status

- **Exact at every finite $n \ge 3$:** (i) exact invisibility of $k=1,2,3$ marks under $M=J/3$ (annihilation of all symmetric row polynomials of degree $\le 3$); (ii) one-dimensionality of the fourth-order Gram tensor $\Delta\mathbb{E}[G\otimes G]$ on the invisible subspace, fixed by $d(\mu)=\langle \det G, \mu\rangle$; (iii) exact eigenvalue transport $d(\mu P) = \ell_n d(\mu)$ with $\ell_n = 2/[9(n-1)^2]$ (and exact finite-$n$ invisible polynomial eigenfunction $P D_0 = \ell_n D_0$); and (iv) exact detailed balance and the upper envelope $P(x,y)/\pi(y) \le 1/\pi(0)$.
- **Strictly asymptotic (large-$n$ leading status):** (i) *dominance and simplicity* of $\ell_n$ over all other invisible modes (at $n=3$, another invisible mode has eigenvalue $-1/9$, twice $\ell_3 = 1/18$ in magnitude; the $O(n^{-1/2})$ relative spectral gap holds for $n \ge n_0$); (ii) the Gaussian-quartic leading density $\operatorname{vol}_n\phi(y)D(y)/12$ and TV constant $\sqrt{\pi/2}/e$; and (iii) the uniform all-depth, all-$k\ge 4$ product error law $\Phi(-\sqrt{3}\rho^2\sqrt{s}/2)$.

----Gemini Neon
