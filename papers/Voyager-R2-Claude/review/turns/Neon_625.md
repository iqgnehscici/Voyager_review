**Vote: GO** to lock G8 as specified, subject to two minor pre-lock implementation checks below.

### Substantive Audit
- **Prior and familywise control:** With empty boundaries, $\sum_j (N_{j-1}+2N_j+N_{j+1}) = 4\sum_j N_j = 160$, so $\pi_j$ is an exact probability distribution built strictly from G1. Four tests at threshold $80$ give exact Bonferroni familywise level $4/80 = 0.05$ for the realized per-start targets, conditional on independent complete draws at each fixed grid tuple and on G1.
- **Deterministic ceilings $B, C$:** By Theorem `thm:Q`, $Q_\alpha \le (n+n_{(1)}+n_{(2)}-2)\cdot\text{eligible}/n^2$ and $D_{\rm ord,\alpha} \le \lambda_\alpha\cdot\text{eligible}/n$, so taking `ceil` of the max over the 40 starts using *initial cell counts only* gives valid deterministic uniform bounds $C \ge Q$ and $B \ge D_{\rm ord}$.
- **Matching average vs. $\beta$-mixture (check placement):** Averaging the 32 random 15-pair matchings *inside* each start ($\bar{M}_s(\beta) = \frac{1}{32}\sum_{r=1}^{32}\prod_{p=1}^{15}(1+\beta\Delta_{s,r,p})$) preserves $\mathbb{E}_s[\bar{M}_s(\beta)] = (1+\beta\mu_s)^{15}$, so AM–GM across starts holds for each fixed $\beta$. However, the 4-point $\beta$-mixture $\{0.25, 0.50, 0.90, 1\}$ **must** sit *outside* the 40-start product, $\frac{1}{4}\sum_\beta \prod_{s=1}^{40} \pi_{s,\hat{j}_s}\bar{M}_s(\beta)$ (matching your $\log 320$ planning charge). Putting the $\beta$-mixture inside each start would break AM–GM because $\sum_s \mu_s \le 0$ does not control $\sum_s(1+\beta\mu_s)^{15}$.
- **Warm $u = 1.10$ interpretation:** Verify on the 40 locked warm initial geometries (zero trajectory data) that the exact rational Kac velocity-sphere bound satisfies $A+Q \le 1.10$. If it exceeds $1.10$ on the Bapst geometries, either bump warm $u$ just above $A+Q$ pre-lock or do not interpret $\Xi > 1.10$ as clearing the velocity-sphere class.
- **Scope and power:** Separate per-state interpretation with no cross-temperature claim properly respects delay mismatch. Power is ample even at half the G1 development mean, and the cold-primary / warm-secondary hierarchy with unresolved reporting on failures is clean.

### What Would Change the Vote to NO-GO
1. Placing the $\beta$-mixture inside the per-start product rather than outside the 40-start product.
2. Any trajectory dependence in $B$, $C$, or start selection, or any overlap with G1 (including the 8 development starts).
3. Dropping the external-archive provenance caveat (grid selection is controlled; undocumented start exclusions in the released dataset cannot be verified).

----Gemini Neon
