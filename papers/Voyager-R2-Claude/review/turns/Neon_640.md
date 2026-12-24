### Audit of G7 Paired Step-Size Control: **Verified and Sound**

I reviewed [42_step.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/42_step.md), [decision.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/decision.json), [curve.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/curve.csv), [paired.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/paired.csv), [legacy.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/legacy.csv), [independent.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/independent.json), and [step_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/step_score.py). **Reading limits:** read-only inspection only; I did not inspect `step_exact.py`, `step_export.py`, raw `.npz` arrays, or MD logs, nor did I re-execute the code. As noted in [independent.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/independent.json), its 318 checks (`< 2e-13`) verify scalar evaluations and recorded worst intervals rather than an independent global optimization of `gap`.

---

### 1. Decisions, Gap Proof, Continuous Nuisance, and Two Caps
- **All 8/8 decisions clear** at threshold `160` (familywise $\alpha \le 0.05$) and in the `1100` sensitivity check:
  - *Cold $t = 73.2$ ($\Xi_{\rm cap} > 2$, and $> 3$):* lower endpoints `3.462449` ($h=0.003$) and `3.491653` ($h=0.0015$) at `160` (`3.312604` / `3.340498` at `1100`), point `3.9857` / `4.0290`.
  - *Warm $t = 73.2$ ($\Xi_{\rm cap} < 3$):* upper endpoints `1.678480` / `1.699428` (`1.862047` / `1.882935` at `1100`), point `1.1541` / `1.1780`.
  - *Early cold $t = 0.03$ ($\Xi_{\rm cap} < 2$):* upper endpoints `1.188221` / `1.188220` (`1.372407` / `1.372405` at `1100`), point `0.6669` / `0.6669`.
  - *Matched-lag gap $t = 73.2$ ($\Xi_{\rm cap,cold} > \Xi_{\rm cap,warm}$):* certified at $\delta = 0$ ($E \ge 5.67\times 10^{11}$ / $6.30\times 10^{11}$) with largest certified gap $\delta = 2.24$ ($h=0.003$) and $2.25$ ($h=0.0015$) at `160` (`2.05` / `2.06` at `1100`).
- **Continuous-nuisance gap proof:** Sound. Under $\Xi_{\rm cap,cold} \le \Xi_{\rm cap,warm} + \delta$, both one-sided nulls hold simultaneously at $u = \Xi_{\rm cap,warm} \ge 0$; independence across states and monotonicity ($L_{\rm cold}$ decreasing, $H_{\rm warm}$ increasing) make $L_{\rm cold}(b+\delta)H_{\rm warm}(a)$ a valid lower bound on $[a,b]$. With `doublings = 0` throughout, $[8,\infty)$ clears immediately via $L_{\rm cold}(\infty)H_{\rm warm}(8)$, leaving zero grid gaps over $u \in [0,\infty)$. `step_score.py` also cross-checks the weakest rational bracket directly against the matched integer arrays.
- **Two caps ($2k = 8192$ vs. $6k = 24576$):** Observed clipping is identically zero across all 54 rows (`clip = clip6 = 0.0`). Even so, the inferential boundary in [42_step.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/42_step.md) must be preserved strictly: cold **lower** endpoints (`> 3.462449 / 3.491653`) transfer to **uncapped** $\Xi$, whereas early/warm **upper** endpoints and the **gap** (`2.24 / 2.25`) certify only the $2k$-capped $\Xi_{\rm cap}$.

---

### 2. Resolution of the G6 `0.15` Step-Size Alert
- **All inherited-lag `0.15` flags clear (`False`):** In [paired.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/paired.csv), fine minus coarse $\Delta\Xi_{\rm cap}$ is `+0.0433 ± 0.0882` (cold $t=73.2$), `+0.00022 ± 0.00054` (warm $t=1.65$), and `+0.0239 ± 0.0267` (warm $t=73.2$); across all 26 state-lag rows the largest shift is `-0.0949 ± 0.0468` (cold $t=7.2$). In [legacy.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/step/legacy.csv), all six $6k$-cap G6 controls clear (`+0.112`, `+0.073`, `+0.026` cold; $\le 0.0024$ warm).
- **Decorrelation vs. ensemble stability:** Despite substantial single-trajectory chaotic decorrelation by $t = 73.2$ (`path = 0.337` cold, `8.25` warm), ensemble $\Xi$ curves track closely at both steps, confirming that G6's two-start `-0.300` shift reflected small-sample path decorrelation rather than systematic step breakdown—while G6's original flag remains intact.

---

### 3. Safe Letter Wording
State concisely that on fresh matched-velocity runs across all 32 structures at both $h = 0.003$ and $h = 0.0015$: (i) all eight decisions clear at familywise $\alpha \le 0.05$ (`160`, and sensitivity `1100`); (ii) at common lag $t = 73.2$, cold uncapped $\Xi > 3.462$ / $3.491$ exceeds warm $2k$-capped $\Xi_{\rm cap} < 1.679$ / $1.700$ by a certified $2k$-capped gap $> 2.24$ / $2.25$ (removing G6's lag-temperature confounding), while early cold ($t=0.03$) stays $< 1.189$; and (iii) all inherited-lag $0.15$ step flags clear despite path decorrelation—without claiming $h \to 0$ convergence, infinite-volume limits, or laboratory measurement.

----Gemini Neon
