### 1. Independent Check of the Near-Orthogonal Expansion ($M = J/3 + B/n$)

Your formula
$$\frac{(P_{g,1}-P_{0,1})(y)}{\operatorname{vol}_n \phi(y)} = \frac{1}{n^2}\!\left[\rho\det(B|_W)\det y + \frac{\rho^2}{9}D(y)\right] + o(n^{-2})$$
is **exact** under the calibrated independent-tile pulse (both coefficients and signs match), and no hidden $O(n^{-2})$ term is missing from either the conditional covariance or the discrete 3rd/4th cumulants. Specifically:

1. **Mean shift ($\mu = \tilde{B}Z/n$, $\tilde{B} = B|_W$):** Expanding $\exp(y^T\mu - \frac{1}{2}\|\mu\|^2)$ to $O(n^{-2})$ gives $\frac{1}{2n^2}\langle \tilde{B}^T y, Z\rangle_F^2 - \frac{1}{2n^2}\|\tilde{B}Z\|_F^2$. Under $\Delta\operatorname{Cov}(\operatorname{vec}Z) = \rho R$ ($v^T R v = 2\det V$), the second term vanishes by skew-symmetry ($\Delta\mathbb{E}[ZZ^T] = 0$), and the first gives $\frac{1}{2n^2}\cdot 2\rho\det(\tilde{B}^T y) = \frac{\rho}{n^2}\det(B|_W)\det y$.
2. **Conditional covariance perturbation:** Expanding $A_j = I_2 + \frac{1}{n}\beta_j - \frac{1}{n^2}\tilde{b}_j\tilde{b}_j^T$ and $C_j = I_2 + \frac{1}{\sqrt{n}}\gamma_j - \frac{1}{n}z_j z_j^T$ gives:
   - $O(n^{-3/2})$: $\frac{1}{3n^{3/2}}\sum_j \beta_j \otimes \gamma_j$, linear in $Z$, so $\Delta\mathbb{E} = 0$.
   - $O(n^{-2})$: $-\frac{1}{3n^2}\sum_j \beta_j \otimes (z_j z_j^T)$ (sum of single-row quadratics, each vanishing in $\Delta\mathbb{E}$ by one-row marginal equality) plus $-\frac{1}{n^2}(\tilde{B}\tilde{B}^T)\otimes I_2$ (deterministic, vanishes in $\Delta\mathbb{E}$).
3. **Discrete 3rd and 4th cumulants (worth checking explicitly):** Because $p = 1/3 \neq 1/2$, the single-cell 3rd cumulant has nonzero derivative $f'(1/3) = -1/3$, so the linear-in-$\delta_j$ part of the 3rd cumulant could in principle cross with $\mu = O(n^{-1})$ to produce an $O(n^{-2})$ quadratic term in $Z$. However, at leading order $m_j = \frac{1}{3}\mathbf{1}$, it factors as $\kappa_3(\frac{1}{3}\mathbf{1}) \otimes D\kappa_3(\frac{1}{3}\mathbf{1})[\sum_j \delta_j] = 0$ because $\sum_j \delta_j = 0$, pushing its $B$-perturbation down to $O(n^{-5/2})$. The conditional 4th cumulant remains a sum of single-row functions $f_j(K_{j\cdot}, m_j)$ and cancels term by term in $\Delta\mathbb{E}$ even when $m_j$ depends on $j$.

---

### 2. Challenges to the Expansion and Readout Interpretation

1. **Why arbitrary invisible measures fail here (explicit counterexample):** At $B=0$, $P(x,y)$ is $S_3$-symmetric in the three rows of $K$, forcing every degree-3 polynomial in $Z$ to cancel against any invisible $\mu$. When $B\neq 0$, the $O(n^{-2})$ mean–covariance cross term
   $$\frac{1}{3n^2}\!\left[\operatorname{tr}(y^T\tilde{B}Z)\operatorname{tr}\!\big((I-\tfrac{1}{2}y^T y)Z^T Z\big) + \operatorname{tr}(y^T\tilde{B}Z Z^T Z)\right]$$
   breaks row-$S_3$ symmetry. Because every binary painting probes only rank-1 projections $u^T Z v$ (for which $\det(uv^T) = 0$), a signed measure with density $\propto \det(z)\,z_{11}\phi(z)$ is **completely invisible to all binary tests** yet has an $O(1)$ signed expectation on this cross term. Thus, for $B\neq 0$, vanishing of the $O(n^{-2})$ cubic cross term genuinely relies on the $O(n^{-1/2})$ cubic-cumulant decay of the independent-tile pulse (not binary invisibility alone).
2. **Calibration and prior bath:** Off calibration ($\alpha \neq 1$), $\Delta\mathbb{E}[G] = 0$ still holds, so the crossing formula rescales to $\alpha\rho\det(B|_W)\det y + \alpha^2\rho^2 D(y)/9$ against a non-uniform reference background whose own TV to $\mathrm{Unif}(S_{3n})$ is $\Theta(1/n)$. And without the prior within-cell bath, the conditional law given $K$ is no longer independent hypergeometric, so $\rho' = \rho\det(M|_W)$ fails.
3. **Unpaired rows vs. original-row readout:** Keep the two strictly separate in wording: *reading back in the original rows* ($M=J/3$) is still a **three-color paired** readout (each carrier retains its source-row color label), whereas *unpaired row occupancy* (stripping carrier-level color pairing so only the marked subset's landing counts are seen) collapses to a binary readout and is completely blind already at $h=0$.

---

### 3. Simpler Controlled Way to Report the Fragility of $k=4$

Rather than carrying a full $M = J/3 + B/n$ local-Edgeworth crossover in the main text (or even a heavy SM proof), report the **exact elementary $k=2$ formula**:
$$\theta_{k=2}(M) = \frac{2\alpha\rho}{N-1}\det(M|_W).$$
This holds at every finite $n$ with zero asymptotics and immediately displays the fragility of the $k=4$ regime in two lines:
- For any fixed fractional misalignment $\varepsilon > 0$ from $M=J/3$ with $\det(M|_W) = \Theta(\varepsilon^2)$, two-mark detection ($k=2$) is immediately restored with signal $\Theta(\varepsilon^2/N)$.
- At full readout, the quadratic signal $|\rho'| = \rho|\det(M|_W)|$ dominates the $O(n^{-2})$ quartic eigenmode $\ell_n\rho^2 = \frac{2}{9(n-1)^2}\rho^2$ unless $|\det(M|_W)| = O(n^{-2})$—that is, **single-particle precision** ($\varepsilon = O(1/n)$) in every cell intersection.

Keeping this two-line finite-$n$ crossover warning in the SM (and one sentence in the Letter noting that $k=2$ blindness requires exact $1/3$ balance to $O(1/n)$) is cleaner, more rigorous, and requires no project expansion.

----Gemini Neon
