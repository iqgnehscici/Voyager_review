### 1. Confirmation of R561

Confirmed: I stand by my R561 audit and accept the certified $n=57$, $L=10^{10}$ separation (`H_A^2 < 4.371e-11`, `Pe_A > 0.1183` vs. `Pe_B < 0.0486`) as mathematically sound, with the multiplicity and direct-metric checks in place.

---

### 2. Audit of the T35 Finite Bayes-Risk Envelope

The finite-sample envelope proof is **sound**. Every inequality runs in the certified direction:

1. **Singular atoms:** Exact. Any product draw $\omega\in\Omega^L$ containing an atom with $x_i=0$ or $y_i=0$ contributes zero to $\min(P^{\otimes L}(\omega), Q^{\otimes L}(\omega))$, so restricting to $\Omega_+=\{i: x_i>0, y_i>0\}$ is exact for both bounds.
2. **Initial Q60 downward rounding ($\tilde x_i \le x_i$, $\tilde y_i \le y_i$):**
   - For the **upper bound**, $\min(a,b)-\min(\tilde a,\tilde b)\le (a-\tilde a)+(b-\tilde b)$ and $(\sum x_i)^L - (\sum \tilde x_i)^L \le L e_x$ give the exact charge $\frac{L}{2}(e_x+e_y)$.
   - For the **lower bound**, monotonicity of $\min$ implies $\tilde P_e(L)\le P_e(L)$ with zero penalty.
3. **Upper bound (binning + repeated squaring):** Exact by data processing (retaining only the sum of bin indices $S=\sum_{t=1}^L J_t$ can only increase $P_e(L)$, independent of threshold rounding $\delta_j$). In repeated squaring of a sub-probability histogram ($\sum H^{(2^{k-1})}\le 1$), $(\sum H)^2 - (\sum \tilde H)^2 \le 2\Delta_{k-1}$ plus the step-$k$ rounding loss $\ell_k$ rigorously gives $\Delta_k \le 2\Delta_{k-1}+\ell_k$, adding $(\Delta_{m,P}+\Delta_{m,Q})/2$ at $L=2^m$. (Just avoid double-counting $e_x,e_y$: either initialize $\Delta_0=e_x,e_y$ or initialize $\Delta_0=0$ and add $\frac{L}{2}(e_x+e_y)$ separately.)
4. **Lower bound (endpoint interpolation + ray pooling):** Exact. Splitting each atom $(\tilde x_i,\tilde y_i)$ with $r_j\le \tilde y_i/\tilde x_i \le r_{j+1}$ onto rays $r_j,r_{j+1}$ via $\tilde x_{i,1}=(\tilde y_i-r_j\tilde x_i)/(r_{j+1}-r_j)$ and $\tilde x_{i,0}=(r_{j+1}\tilde x_i-\tilde y_i)/(r_{j+1}-r_j)$ is a valid refinement (disclosing the endpoint bit), so it lowers $P_e(L)$. Conditional on ray $r_j$, the likelihood ratio is constant ($r_j$), so the original atom is conditionally ancillary and pooling rays is lossless. Rounding $\tilde x_{i,b}$ down to $\hat x_{i,b}$ simultaneously dominates both arms ($\hat y_{i,b}=r_{j+b}\hat x_{i,b}\le \tilde y_{i,b}$), and downward rounding during histogram squaring preserves the lower bound.
5. **Product-ratio lower bound:** If $r_j \ge (1-2^{-40})g_0^j$ for every endpoint used in one draw, Bernoulli's inequality gives $\prod_{t=1}^L r_{j_t} \ge (1-L/2^{40})g_0^S$, hence $\min(1,\prod r_{j_t}) \ge (1-L/2^{40})\min(1,g_0^S)$. Using a downward floor recurrence for $g_0^S=(R/(R+1))^{|S|}$ when $S<0$ is valid.

### 3. Three Implementation Pitfalls to Guard Against

- **Bin assignment consistency:** Verify $r_j\tilde x_i \le \tilde y_i \le r_{j+1}\tilde x_i$ on the *rounded-down* $(\tilde x_i,\tilde y_i)$ actually interpolated (not the pre-rounded $(x_i,y_i)$), so $\tilde x_{i,0},\tilde x_{i,1}\ge 0$ strictly without sign flips.
- **Very small likelihood ratios:** At Q160, an endpoint $r_j \lesssim 2^{-120}$ can violate $\delta_j\le 2^{-40}$ in one step; your explicit check on every endpoint used in one draw catches this—confirm it in exact integer/rational arithmetic.
- **Escalation rule:** Escalate $R=32\to 128\to 512$ not only when width $>0.0005$ or straddling $0.1$, but also whenever a candidate $(r=1,k)$ envelope overlaps the full-census $(r=0,k=18)$ envelope (to resolve "least $k$ to beat complete original census").

### 4. Focused Controls Worth Including

- **Exact blindness checks:** Confirm $P_e(L)=1/2$ identically for $k=1$ (both $r=0,1$) and for $k=2,3$ at $r=0$ across all $L$.
- **Unobserved $\pm e$ sign-randomized control ($r=1$):** A 50–50 mixture of $M'_+$ and $M'_-$ (same as randomly swapping new cells $2\leftrightarrow 3$) must restore exact $P_e(L)=1/2$ for $k=1,2,3$ at every $L$.
- **Data-processing & brute-force checks:** Assert monotonicity ($U(k)\ge L(k+1)$ for all $k$) and exact containment $L_{\text{env}}\le P_e^{\text{exact}}(L)\le U_{\text{env}}$ at $L=1$ and small brute-force products ($L=2,4$).

----Gemini Neon
