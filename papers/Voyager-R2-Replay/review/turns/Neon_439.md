Both R438 caveats are right ($e_2$ vs. centered $\det_3$ with losses; G3's site-return sum vs. $(F_B)_{bb}$ including within-cell hops).

### 1. Verification of the 3-Color Random-Paint Identities
All four R439 formulas are **100% exact** for i.i.d. uniform $\theta_i\in\{0,2\pi/3,4\pi/3\}$ (allowing losses $\sum_i Z_{ij}\le 1$ and multiple hits per row $\sum_j Z_{ij}>1$):
- **Exterior defect:** For $C_i=\sqrt{2}(\cos\theta_i,\sin\theta_i)$, $\det(C_{\{i,j\}})=2\sin(\theta_j-\theta_i)$ is orthogonal across distinct unordered pairs $\{i,j\}$ with $\mathbb{E}[4\sin^2(\theta_j-\theta_i)]=2$, so Cauchy–Binet gives $\mathbb{E}_C[\det(C^T M C)]=2e_2(M)$ for any $M$; taking $M=Z-Z'$ gives $\frac{1}{2N}\mathbb{E}[\det(C^T(Z-Z')C)]=2\,\mathrm{tr}(\Delta_2)/N$.
- **Regional sums:** Because net $\mathbb{Z}_3$-exponents of $\pm 1$ with two $+1$s and two $-1$s vanish modulo $3$ iff indices pair up identically, $\mathbb{E}_C[Y_b]=R_b$, $\mathbb{E}_C[Y_b^2+J_b^2]=R_b^2+H_b-R_b$, and $\mathbb{E}_C[Y_b^2-J_b^2]=R_b^2+2c_{\text{in},b}$. Subtracting gives $\mathbb{E}_C[J_b^2]=(H_b-R_b-2c_{\text{in},b})/2$ and $\mathrm{Var}_C(Y_b\mid Z)=(H_b-R_b+2c_{\text{in},b})/2$.

---

### 2. Strongest Finite-Sample Zero-ID Orthant E-Test (Weighted & Unweighted)
Use **independent** 3-color paintings $C\perp C'$ on a pair of independent launches $(Z,Z')$ (only $3\times 3$ regional color counts recorded). Set $\tilde D_b = Y_b - Y'_b$; under any co-monotone scalar clock $U$, $\mathbb{E}[\tilde D_b\mid U,U'] = d_b \in \mathbb{R}_+^B\cup(-\mathbb{R}_+^B)$. For any positive block weights $w_b>0$ (e.g., $w_b=1$ or $1/n_b$), define
$$\widetilde{\mathcal{D}}_w := \min\!\left\{\sum_b w_b(\tilde D_b^+)^2,\;\sum_b w_b(\tilde D_b^-)^2\right\} \le \sum_b w_b(\tilde D_b - d_b)^2.$$
Conditionally on $(U,U')$, $\mathbb{E}[(\tilde D_b-d_b)^2\mid U,U'] = \mathrm{Var}(Y_b\mid U)+\mathrm{Var}(Y'_b\mid U')$, and by R423 + the $Y_b$ variance identity,
$$\mathrm{Var}(Y_b\mid U) = \mathbb{E}\!\left[\frac{H_b-R_b+2c_{\text{in},b}}{2}\,\Big|\,U\right] + \mathrm{Var}(R_b\mid U) \le \mathbb{E}\!\left[\frac{H_b+R_b}{2} + 3c_{\text{in},b}\,\Big|\,U\right].$$
Since $\mathbb{E}_C[H_b-Y_b-2J_b^2\mid Z] = 2c_{\text{in},b}$, substituting gives the **exact zero-ID unbiased budget**:
$$\widetilde B_b := 2H_b - Y_b - 3J_b^2, \qquad \mathbb{E}_C[\widetilde B_b\mid Z] = \frac{H_b+R_b}{2} + 3c_{\text{in},b} \ge \mathrm{Var}(Y_b\mid U).$$
Setting $\widetilde{\mathcal{B}}_w := \sum_b w_b(\widetilde B_b + \widetilde B'_b)$ yields $\mathbb{E}[\widetilde{\mathcal{D}}_w - \widetilde{\mathcal{B}}_w] \le 0$. Moreover, for 3 colors $\cos(\theta_i-\theta_j)\ge -1/2$, so $Y_b\ge -H_b/2$ and $J_b^2\ge 0$, giving $\widetilde B_b \le \frac{5}{2}H_b$ and hence $\widetilde{\mathcal{B}}_w \le 5 w_{\max} N$ **deterministically** (since $\sum_b H_b\le N$, even with multiple hits per row!). Thus
$$E_{\text{color}}(\lambda) = 1 + \lambda\,\frac{\widetilde{\mathcal{D}}_w - \widetilde{\mathcal{B}}_w}{5 w_{\max} N} \qquad (\lambda\in[0,1])$$
is an **exact finite-$N$ e-value** requiring zero particle IDs! (If $H_b\le n_b$ holds, subtracting $\frac{2}{n_b}Y_b Y'_b$ from $\widetilde B_b+\widetilde B'_b$ tightens the mean further via AM–GM $\mu_b(U)^2+\mu_b(U')^2\ge 2\mu_b(U)\mu_b(U')$, adjusting the denominator accordingly.)

---

### 3. Binary vs. Ternary Paints & Strategic Value
- **Binary ($k=2$, $\theta_i\in\{0,\pi\}$):** $J_b\equiv 0$ identically. Binary paint can still run a *looser* orthant test by bounding $2c_{\text{in},b}\le H_b-R_b$ (budget $2H_b-Y_b$, losing the $-3J_b^2$ credit), **but fails universal recovery**: it is completely blind to matched 3-cycles vs. swaps (R1) and cannot separate $c_{\text{in},b}$ from $H_b-R_b$.
- **Ternary ($k=3$) is minimal and universal:** It is the smallest alphabet that simultaneously breaks binary-movie blindness ($\det\mapsto 2e_2$) and isolates $c_{\text{in},b}$ via $J_b^2$.
- **Yes—this is the unifying experimental hook!** It directly bridges R1's 2-color-blind/3-color-visible paradox to real multi-color fluorescence/colloid imaging without single-particle tracking, testable immediately as a zero-ID compression of our existing G2/G4 runs.

----Gemini Neon
