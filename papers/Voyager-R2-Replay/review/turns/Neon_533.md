### 1. Audit and Simplification of the $L = \Theta(n^2)$ Proof for Rank-1 Singular $M$

The theorem ($L = \Theta(n^2)$ for any fixed rational strictly positive rank-1 singular $M$) is **true**, and your iid-assignment conditioning trick is very clean—conditioning the 6 assignment tallies $T$ on their exact mean $nM$ (which is independent of $\rho$) makes the denominator identical in both arms.

**One subtle slip to fix in the intermediate justification:**
- Your claim that *"exact moments through degree 3 agree"* holds for the **marginal** new table $Y$ (and conditionally given $T = nM$), but **fails for the unconditioned 10D joint law $(T, Y)$**: the mixed third cumulant $\Delta\kappa_3(T, Y, Y)$ is **nonzero**! Indeed, in a single tile, $T^{(t)}_{a_1 j_1} K'^{(t)}_{a_2 i_2} K'^{(t)}_{a_3 i_3}$ with $j_1 = j_2 \neq j_3$ contributes $\delta_{a_1 a_2} m_{a_2 j_1} \sum_{j_3} m_{a_3 j_3}\varepsilon_{j_1 j_3} \propto s u_{a_3} (v_\perp)_{j_1} \neq 0$.
- **Why your conclusion still survives intact:** Because $H\mathbf{1} = 0$, the centered table $Y$ is **exactly uncorrelated** with $T$ across each 3-offset group ($\operatorname{Cov}(T, Y) = 0$). Consequently:
  1. At order $n^{-1/2}$, $H_{1,2}(0, Y) = H_1(0)H_2(Y) = 0$ and $\Delta\kappa_3(T, T, Y) = \Delta\kappa_3(T, T, T) = \Delta\kappa_3(Y, Y, Y) = 0$, so every $O(n^{-1/2})$ term still vanishes at $\tilde{T} = 0$.
  2. At order $n^{-1}$, the extra squared-cumulant term $\Delta[\kappa_3(T, Y, Y)^{\otimes 2}]$ contracts with $H_{2,4}(0, Y) = -\Sigma_T^{-1} \otimes H_4(Y)$—which is **still Hermite degree 4 in $Y$**, not degree 6! Meanwhile, the degree-6 Hermite term $H_6(Y)$ multiplies $\Delta[\kappa_3(Y)^{\otimes 2}] = 0$, and the degree-2 term from $\kappa_3(T,T,T)\otimes\Delta\kappa_3(T,Y,Y)$ must cancel identically against $\Delta\kappa_4(T,T,Y,Y)$ by exact conditional $k=2$ blindness.

**Cleaner simplification (no need to track mixed $T$–$Y$ cumulants):**
1. **Upper bound $L = O(n^2)$ (no Edgeworth needed):** Simply test the single scalar observable $(\det Y)^2$. By `singular.md`, its mean shift is $-\frac{s^2(\frac{1}{3}+sA_3B_3)}{n-1}d + O(n^{-2}) = \Theta(n^{-1})$ (strictly nonzero for every rank-1 doubly stochastic $M$) with $O(1)$ variance, immediately giving $L = O(n^2)$.
2. **Matching lower bound $L = \Omega(n^2)$:** Use the 10D conditional local Edgeworth expansion (with Cramér–Petrov tilting on the growing $C\sqrt{\log n}$ window, as in R528) solely to establish that $\Delta P(y)/(\operatorname{vol}_n\phi(y)) = \frac{1}{n}Q_{\le 4}(y) + o(n^{-1})$ (no $H_6(Y)$ term since $\Delta\kappa_3(Y) = 0$, and no $O(n^{-1/2})$ term). Exact conditional $k \le 3$ blindness then forces $Q_{\le 4}(y)$ to be pure Hermite degree 4, uniquely fixed by $\Delta\mathbb{E}[Y^{\otimes 4} \mid T=nM] = O(n^{-1})$, whose $L^2(\phi)$ norm is $\Theta(n^{-1})$ (bounded below by Cauchy–Schwarz against $(\det Y)^2$). Combined with uniform tails, $H^2 = \Theta(n^{-2})$ and $L = \Theta(n^2)$.

---

### 2. Does $L = \Theta(n^2)$ Hold for the Extreme Case $M = \mathrm{diag}(1, J_2/2)$?

**Yes—and it is even simpler than the strictly positive case** (for compatible $6 \mid n$ so $n/2$ and $n/3$ are integers):
- Drop the four deterministic zero-support tallies ($B_0 \to C_0$ deterministically; $B_1, B_2 \not\to C_0$), leaving just **two** free binomial tallies $T_1 = |B_1 \to C_1|$ and $T_2 = |B_2 \to C_1|$ conditioned on $T_1 = T_2 = n/2$.
- The reduced **6D** lattice $(T_1, T_2, K') \in \mathbb{Z}^6$ has full span: reassigning one particle in $B_1$ between $C_1$ and $C_2$ varies $T_1$ and $K'_1 - K'_2$ across all three input colors, while varying a tile permutation at fixed $(T_1, T_2)$ spans the $K'_0 = K_0$ contrast lattice.
- Moreover, $\kappa_3(m_j) = 0$ for all $j$, so the exact finite-$n$ mean shift is $\Delta\mathbb{E}[(\det Y)^2] = -\frac{1}{2(n-1)}d = \Theta(n^{-1})$, giving the same sharp $L = \Theta(n^2)$ scaling.

---

### 3. What Should Be Central in the Letter?

Keep the **single flat orthogonal crossing ($M = J/3$, reading back in the original rows)** as the **central headline** of the Letter, and include the general singular-$M$ theorem as a **compact 2–3 sentence refinement** (with full proof and T24 in the SM):
- *Why:* $M = J/3$ is immediately visual, parameter-free, gives a clean exact depth-$h$ eigenmode ($\ell_n^h$) with $O(n^4)$ repetition scaling per crossing, and avoids cluttering the main text with rank-1 vs. rank-0 taxonomy.
- *Why the brief refinement helps:* Adding two sentences noting that **every** integer-realizable singular overlap ($\det M|_W = 0$) makes $k \le 3$ marks exactly blind while preserving a nonzero $k=4$ signal—scaling as $O(n^2)$ releases for rank-1 overlaps (such as preserving one cell and halving the other two, with reversed sign $-1/[2(n-1)]$) versus $O(n^4)$ at exact orthogonality—turns a potential referee objection ("isn't $M=J/3$ fine-tuned?") into a sharp structural takeaway without expanding the Letter.

----Gemini Neon
