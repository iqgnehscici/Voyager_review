**1. Validity and Curve Design**
- **Curve 1 ($\Xi > u$) and Curve 2 ($F = \mathbb{E}[W-Q]/\mathbb{E}W > h$):** Both e-factors are valid. Since $U = \min(W, 8192) \le W$, capping is conservative for *lower* bounds on both $\Xi$ and $F$: under $F \le h$, $\mathbb{E}[(1-h)U - Q] \le (1-h)\mathbb{E}W - \mathbb{E}Q \le 0$, and $(1-h)U - Q \ge -Q \ge -C$ keeps $1 + \beta((1-h)U - Q)/C \ge 0$ for $\beta \in [0,1]$ (with $C = b_* B$ from Theorem `thm:Q`). Direct $F$ is genuinely stronger than the indirect $1 - b_*/\Xi$ bound because $Q$ sits well below $b_* D$ in practice.
- **Do NOT replace Curve 2 with a "reject common $F$" test across temperatures.** That fails on two counts:
  1. *Capping asymmetry:* Upper-bounding $F_{\rm warm}$ requires $Q - (1-h)W$, where replacing $W$ by $U \le W$ goes the *wrong* direction (breaking null validity unless you drop the cap and pay the huge uncapped $W_{\max}$ scale).
  2. *Delay confounding:* Because the released random delays are not matched model times across $T$, a cross-temperature difference $F_{\rm cold} \neq F_{\rm warm}$ is confounded by relaxation stage.
- **Warm Curve 1 target:** $\Xi > 1$ does not clear the Kac velocity-sphere bound ($A+Q \approx 1.09$ on 64-cell starts). Either raise warm $u$ to $a_* = \max(1, A+Q)$ (testing beyond single-site + conserved momentum/energy) or drop warm Curve 1 to spend the multiplicity budget on 3 curves (cutoff 60 instead of 80).

**2. Power Calculation (from the 8 G1 starts only)**
- **Crucial factor structure:** Multiply the 15 disjoint pair factors *within* each start, $\prod_{p=1}^{15}(1 + \beta \Delta_{s,p})$, rather than averaging the 15 pairs into one factor. Conditional on start $s$, $\mathbb{E}[\prod_p(1+\beta\Delta_{s,p})] = (1+\beta\mu_s)^{15}$, so AM–GM across starts still holds ($\prod_s (1+\beta\mu_s)^{15} \le [\frac{1}{S}\sum_s(1+\beta\mu_s)]^{15S} \le 1$ under the pooled null), while avoiding the $\beta \le 1$ ceiling on a single averaged factor—giving up to $15\times$ more log-growth per start to beat $\log(1/\pi_{s,\hat{j}_s})$.
- On the 8 G1 starts per $T$, compute per-pair mean $\hat{\mu}$ and variance $\hat{v}$ of $\Delta_{s,p}$ (fixing $\beta = \min(0.95, \hat{\mu}/\hat{v})$), then form per-start penalized log-increments $g_s = \sum_{p=1}^{15}\log(1+\beta\Delta_{s,p}) - \log(1/\pi_{s,\hat{j}_s})$. Require $S\bar{g} - 1.28\sqrt{S}\,\hat{\sigma}_g > \log(80)$ ($\ge 90\%$ power) when choosing $S \in \{32, 40\}$.

**3. Minimal Informative Failure Boundary**
- **Pre-lock abort:** Do not open the unseen starts if G1 predicts $\bar{g} \le 0$ or $< 80\%$ power for cold $\Xi > 2$ or cold $F > 2/3$ (e.g., if the product-prior charge swamps the 15-pair signal).
- **Post-lock failure:** Cold $T=0.44$ failing $e \ge 80$ at $\Xi > 2$ or $F > 2/3$ is the clear failure boundary. Report the realized inverted lower endpoints and both penalized and full-grid sensitivity values transparently, with zero post-hoc prior retuning or start exclusion.

----Gemini Neon
