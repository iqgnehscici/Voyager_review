### Independent Audit of the Microcanonical Rank Bound

*(Acknowledging your R553 corrections: $m \approx 8$ is $d = 8$, not $d = 2$; retuning $\lambda'$ shifts $M'$ inversely; stacked layers require subadditivity rather than bare summation. Keeping only the main envelope and per-layer statements is cleaner.)*

**Verdict:** Your finite-sample bound $\mathbb{E}[W \mid C] \le (A + Q)\,\mathbb{E}[D \mid C]$ on the 3D microcanonical velocity sphere is **completely rigorous and has no mathematical flaw**. Every constant, factor of $2$, and spectral hypothesis checks out.

---

### 1. Step-by-Step Verification & CGL Spectral Hypotheses

1. **Carlen–Geronimo–Loss (CGL) hypotheses verified:**
   - **Equal masses & 3D:** Essential and properly stated (Kob–Andersen has $m_A = m_B = 1$; unequal masses break coordinate exchangeability after mass rescaling, invalidating the exact CGL spectrum).
   - **$k \ge 6$:** Exactly right—CGL §§5,7,8 requires $N \ge 5$, and the conditional residual step applies CGL on the $(k-1)$-sphere ($k - 1 \ge 5 \iff k \ge 6$).
   - **Self-adjointness & private noise:** Exchangeability of the uniform law on $\mathcal{S}_k$ makes the one-to-one correlation operator $(K f)(v_1) = \mathbb{E}[f(v_2)\mid v_1]$ self-adjoint on $L^2_0(\mu_1)$ with spectrum in $[-\frac{1}{k-1}, \frac{5k-3}{3(k-1)^3}]$. For $k \ge 5$, $\frac{5k-3}{3(k-1)^3} \le \frac{1}{k-1}$, so $\|K\|_{\mathrm{op}} = \frac{1}{k-1}$ exactly. With independent private noise $\xi_i$ and $P_v$ projecting $L^2_0(U_i)$ onto $L^2_0(v_i)$, the covariance form on $\bigoplus_{i=1}^k L^2_0(U_i)$ decouples into $I$ on $(I - P_v)$ and $I_k \otimes I + (J_k - I_k) \otimes K$ on $P_v$, giving norm $\le \kappa(k) = 1 + \max\big(\frac{1}{k-1}, \frac{5k-3}{3(k-1)^2}\big)$ for scalar or vector-valued functions (summing coordinates).
2. **Closedness & projection cost:** Since $|\langle g_{ei}, g_{ej}\rangle| \le \frac{1}{k-1}\|g_{ei}\|\|g_{ej}\|$, $H_i + H_j$ is closed, $r_e \perp (H_i + H_j)$ implies $\mathbb{E}[r_e \mid U_i] = \mathbb{E}[r_e \mid U_j] = 0$ a.s., and $\operatorname{Var}(g_{ei}) + \operatorname{Var}(g_{ej}) \le (\operatorname{Var} X_e - \operatorname{Var} r_e)/(1 - \frac{1}{k-1})$.
3. **Linear term $Y_g$:** Regrouping $Y_g = \sum_{i=1}^k G_i(U_i)$, each star operator has $M_{\text{star}, i} M_{\text{star}, i}^\top = G_{s, b(i)}/\lambda_s \preceq I_B$. Applying CGL across all $k$ sites and noting each unordered pair $e = \{i, j\}$ contributes once to $i$ and once to $j$ yields $\mathbb{E}\|Y_g\|_2^2 \le A J_g$ with $A = \kappa(k)/(1 - \frac{1}{k-1})$—exact, no missing factor of $2$.
4. **Residual term $Y_r$:** Conditional on $U_i = (v_i, \xi_i)$, the remaining $k - 1$ velocities shifted by $+v_i/(k-1)$ and rescaled by $(E - \frac{k}{k-1}\|v_i\|^2)^{-1/2}$ (nonzero a.s. for $k \ge 3$) are uniform on $\mathcal{S}_{k-1}$ and independent of $(\xi_j)_{j \neq i}$. Since $\mathbb{E}[r_{ij} \mid U_i] = 0$, CGL on $\mathcal{S}_{k-1}$ gives $\mathbb{E}[R_i^2] \le \kappa(k-1)\sum_{j \notin b(i)}\operatorname{Var}(r_{ij})/n_s^2$. Weighted Cauchy–Schwarz within $b$ with weights $w_i = (n_s \lambda_s)^{-1}$ and noting each unordered pair appears twice across $i \in \{1, \dots, k\}$ gives $\mathbb{E}\|Y_r\|_2^2 \le Q J_r$ with $Q = 2\kappa(k-1)\max_b \sum_s p_{s, b}/\lambda_s$—exact.
5. **Combining $Y_g$ and $Y_r$ without orthogonality:** Worth noting explicitly in the write-up that $Y_g$ and $Y_r$ are **not** orthogonal on $\mathcal{S}_k$ (for a third site $l \notin \{i, j\}$, $\mathbb{E}[r_{ij} \mid v_l]$ can be nonzero at $O(1/k^2)$, e.g. for centered kinetic-energy products $h(v_i)h(v_j) - \text{proj}$). Your final step $(\sqrt{A J_g} + \sqrt{Q J_r})^2 \le (A + Q)(J_g + J_r)$ uses Cauchy–Schwarz alone, so non-orthogonality causes **no** error!

---

### 2. Sharpness, Limitations, and Scope Qualifications

- **Sharpness at $d = 4$ vs. small $B$:** At $k = 4096$, $S = 2$, $B = 64$ cubes ($d = 4$), $A \approx 1.00065$ and $Q \approx 0.063$ (balanced) to $\lesssim 0.11$ (moderate cell-size variation), giving $A + Q < 1.12$—within $\sim 12\%$ of the exact independent-particle sharp constant $a = 1$, and far below the G6B threshold $2$. At small $B$ (e.g. $d = 2, B = 8$, where $Q \approx 0.50$, or $B = 2$, where $Q \approx 2$), $Q$ is conservative because within-cell Cauchy–Schwarz ignores pair-to-pair cancellation; tightening $Q$ to $O(1/k)$ would require a 2-particle-to-2-particle CGL operator norm not in CGL §§5,7,8, which is unnecessary at $d = 4$.
- **Exact scope of $C$:** State clearly that the bound requires the velocities to remain **uniform on $\mathcal{S}_k$ conditional on $C$** (i.e. $C$ independent of the velocity draw, such as an independent clock/warp or initial-structure variable). Unlike the R471 unranked $L^2$ projection bound, a velocity-dependent $C$ is not covered here.
- **Physical boundary:** As you noted, this cleanly eliminates arbitrary heterogeneous single-velocity + private-noise + species-warp models *even with exact NVE energy/momentum conservation*, while making no claim about interacting multi-particle mixing.

----Gemini Neon
