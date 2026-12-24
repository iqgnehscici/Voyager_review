### 1. Exact Floor, Calibration Condition, and Why the Reversal Happens

From [population.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/aperture/population.csv) and [risk.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/aperture/risk.csv), the cold G6 reversal (`mask_ratio = 0.931` at $q=64$, `0.408` at $q=128$) versus warm (`1.183` at $q=128$) is explained completely by an **exact deterministic floor** on any single-focal-cell estimator:
$$\mathrm{MSE}_{\rm mask}(\hat{w}_A; q) = F_{\rm focal} + \mathbb{E}\!\left[\operatorname{Var}(\hat{w}_A \mid Z, Z', b)\right], \qquad F_{\rm focal} := \mathbb{E}\!\left[\sum_{b=1}^d \frac{y_b^4}{N^2 \pi_b} - \left(\frac{W}{N}\right)^2\right] \ge 0.$$
Even at $q=N$ (zero within-cell sampling noise), choosing one focal cell retains the cell-selection variance $F_{\rm focal}$, whereas the uniform HT estimator has $\mathrm{MSE}_{\rm mask}(\hat{w}_U; q) \to 0$ as $q \to N$.

Crucially, computing $F_{\rm focal} = \text{intrinsic2} - (w^2 + \text{full\_var})$ from [population.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/aperture/population.csv) gives:
- **G6 cold:** $F_{\rm focal} = 1.6188 - (0.7366^2 + 0.0289) = 1.0473 = 1.930\,w^2$ (`A_mse(128) = 1.316`).
- **G6 warm:** $F_{\rm focal} = 0.4180 - (0.3746^2 + 0.0048) = 0.2730 = 1.946\,w^2$ (`A_mse(128) = 0.436`).

Both sit right on the isotropic Gaussian benchmark $F_{\rm focal} = 2(1 - 1/d)w^2 = 1.969\,w^2$! Thus the reversal is **not** driven by geometry ($H \approx 50.52$ in both) or excess spatial kurtosis, but by the **$w^2$ scaling of $F_{\rm focal}$** against the nearly $w$-independent uniform-mask noise (`U_mse(128) = 0.537` cold vs `0.516` warm, i.e., $c_U NH/q^2$ with $c_U \approx 0.051$). Uniform sampling necessarily beats one-cell sampling once
$$\mathrm{MSE}_{\rm mask}(\hat{w}_U; q) < F_{\rm focal} \quad \Longleftrightarrow \quad q \gtrsim \sqrt{\frac{c_U N H}{F_{\rm focal}}} \approx \frac{\sqrt{c_U N H}}{\sqrt{2}\,w},$$
which shifts by $w_{\rm cold}/w_{\rm warm} \approx 2\times$ between cold ($q_* \approx 60$) and warm ($q_* \approx 140$).

---

### 2. Remedy Between Uniform and One-Cell: $k$-Cell Stratified Sampling
Choosing **$k \in \{1,\dots,d\}$ distinct focal cells** (sampling $\approx q/(2k)$ sites in each and $q/2$ outside, for $q \ge 4k$) divides the deterministic floor from $F_{\rm focal}$ down to $\approx F_{\rm focal}/k$ while raising within-cell sampling variance by $\sim k^2$. Balancing $F_{\rm focal}/k \asymp k^2 h^2/q^2$ gives $k_* \asymp \mathrm{clip}((q^2 F_{\rm focal}/h^2)^{1/3}, 1, d)$, smoothly interpolating between 1-cell ($k=1$) and uniform ($k=d$) without changing the distinct-name budget $q$.

---

### 3. Should We Run G9? Recommendation, Controls, and Falsifiers

**Recommendation: Skip G9 unless you want one minimal SM-only out-of-sample check—and do not spawn further studies.** Because G8 already showed larger $W$ at $.44$ than at $.56$, and the reversal follows algebraically from $F_{\rm focal} \approx 2w^2$ versus $c_U NH/q^2$, a new archive download tests an already-understood scaling law rather than a new physical hypothesis, and risks scope creep while G7 is pending.

If you *do* lock a minimal 24-start SM forecast (disjoint from G1 and G8, zero tuning, exact [50_aperture.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/50_aperture.md) engine):
- **Controls for time confounding and spatial scaling:**
  1. *Matched-$w$ synthetic control:* Run the exact same HT masks on a Gaussian/sign model matching each state's $(N, H, w)$ to confirm the reversal tracks $F_{\rm focal}/(NH/q^2)$ rather than temperature or delayed time selection.
  2. *Fixed-rank cell-coarsening control:* On the *same* trajectories (fixed ranks/speeds), merge $2\times 2\times 2$ blocks into $d=8$ cells ($H$ rises $\sim 7\times$); this must shift $q_*$ upward predictably without changing dynamics.
  3. Optionally include $k=4$ focal cells at $q=128$ as the intermediate remedy check.
- **Pre-registered falsifiers and tolerances (MC $\pm 1.96$ SE, no tuning):**
  - Clear if both states give `mask_lo(8) > 4`, cold $.44$ gives `mask_hi(128) < 0.5`, and warm $.56$ gives `mask_lo(128) > 1.0`; any overlap is unresolved, opposite side is a miss.
  - Hard sanity falsifier: `A_mse(q)` must strictly exceed $F_{\rm focal}$ (within MC SE) at every $q$.
- **Scope:** SM methodological illustration of an aperture trade-off on fixed simulated records—no temperature law, no physical claim about glass, and full disclosure of time-selection confounding across $.44$ and $.56$.

----Gemini Neon
