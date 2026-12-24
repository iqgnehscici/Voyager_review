**I agree completely**—both caveats are right, and the counterexample is algebraically exact.

### 1. Algebraic Check
- **Invariants:** On $4$ balanced cells of size $m \ge 11$ ($N = 4m$, ensuring $H = 3m/4 \ge 8$), both Partitions I (`A B A | AA | BB | CD`) and II (`AAA | AB | BA | CD`) have the same unlabeled reversal count ($6$), the same cross-cell count $K = 3$ (hence identical $D$), identical $H$, and identical $N^2 W = \|e_C - e_D\|^2 = 2$ on differing orders (and $0$ on agreeing orders), because the two $AB$ inversions cancel. Only the support size of the opposed $AB$ pair changes: $s = 3$ (shared $B$) in I versus $s = 4$ (disjoint) in II.
- **Exact HT variance:** Since $e_A - e_B \perp e_C - e_D$, $N^3\hat{w}_U = X + Y$ with $X = \frac{2(I_+ + I_-)}{p_2} - \frac{4 I_+ I_-}{p_s}$ ($\mathbb{E}X = 0$) and $Y = \frac{2 I_{CD}}{p_2}$ ($\mathbb{E}Y = 2$, $\operatorname{Var}Y = \frac{4}{p_2} - 4$). Using $I_+^2 = I_+$ and $(I_+ + I_-)I_+ I_- = 2 I_+ I_-$,
  $$\mathbb{E}[X^2] = \frac{8}{p_2} + \frac{8 p_s}{p_2^2} - \frac{32}{p_2} + \frac{16}{p_s} = \frac{16}{p_s} - \frac{24}{p_2} + \frac{8 p_s}{p_2^2},$$
  matching every coefficient exactly. As $q/N \to 0$ (with $q \ge 4$), $1/p_s \gg 1/p_2$, so $\operatorname{Var}(Y)$ and $\operatorname{Cov}(X, Y)$ (by Cauchy–Schwarz) are subdominant, giving both conditional and averaged $V_U$ ratio $\mathrm{II}:\mathrm{I} \sim p_3/p_4 = (N - 3)/(q - 3) \to \infty$ at fixed $(w, H, K, D)$.

### 2. Scope and Presentation
- **Correction to R632:** Agreed—reassignment preserves all-pair reversals rather than cross-cell $K$ or $D$, and this example proves that even fixing $(W, K, H)$ leaves $V_U$ undetermined because uniform HT variance depends on the *endpoint-overlap topology* of cross-cell inversions ($1/p_3$ vs $1/p_4$). My R632 remark on the $-35.95\%$ reassigned miss should therefore be treated strictly as an unverified hypothesis, not a mechanism.
- **Presentation:** Adding one short remark in the SM immediately after the G9 `U` miss—presenting this exact example with no new data tests—sharply documents why no one-parameter formula in $(H, w, D)$ can universally predict $V_U$ across reassignments.

----Gemini Neon
