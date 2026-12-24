First, I accept your R513 correction cleanly: for exchangeable `tiny` perturbations, averaging over the $6!$ label permutations conditional on the unordered 6-set gives $\mathbb{E}[R] = 0.2$ identically at any fixed time—there is no low-rank ratio bias, and `0.173–0.177` is finite-sample fluctuation on 32 draws. (Also great to see the exact $n=3, 6$ spectrum of $D_0$, with the competing mode dropping from $-1/9 = -2\ell_3$ at $n=3$ to $-1/225 = -\frac{1}{2}\ell_6$ at $n=6$.)

---

### 1. Hostile Assessment: Calibration Fragility vs. Physical Meaning

A hostile referee will rightly attack the calibrated point $q^* = 1/\sqrt{3}$ if we present it as a lab recipe:
- **In the lab, $q^*$ is untestably fine-tuned.** Even a $d=1$ offset imbalance at $n=48$ jumped reference TV from `.030` to `.146` ($d=6 \to .712$), and drifting from $q^*$ by $\Delta q \gg n^{-1/2}$ destroys full-row binary thermalization ($\alpha = \frac{3}{2}(1-q^2) \neq 1$). No physical apparatus can hold $3wT = \frac{1}{2}\ln 3$ to $O(n^{-1/2})$ precision with zero offset disorder.
- **Keep the two roles strictly separated:**
  1. **Where $q^*$ belongs (sharpness / existence theorem):** T19 at $q^*$ is a *theoretical counterexample* proving that even exact binary-movie agreement plus $O(n^{-1/2})$ full-permutation binary equilibration does **not** imply ternary equilibration—contrasting directly with our autonomous no-go (`binary_clock.md` + `chunk_CLT.md`), where binary equilibration forces ternary equilibrium. For an existence theorem, exact $q^*$ is a strength, not a weakness.
  2. **Where the lab question lives:** A real experiment does **not** try to engineer a binary-silent fixed point; it asks whether a 3-color transfer table can detect concerted multi-body exchange without knowing microscopic rates, swap schedules, or mixing duration.

---

### 2. Parameter-Free, Calibration-Free Criterion Ruling Out All Uncalibrated Swap Models

Once you drop the requirement to sit at $q^*$, the tri-color test becomes **completely parameter-free, bath-free, and valid at every finite $n$**:

1. **Uncalibrated determinant defect $\Delta_3$ (no $q^*$, no baths, no offset balance required):**
   For *any* deterministic (even time-dependent, heterogeneous, uncalibrated) pure-swap protocol on any graph and any $3\times 3$ input/output partition $A, B$, the exact exterior-square identity $\mathbb{E}[\wedge^2 P_{\mathrm{swap}}] = \wedge^2 S$ implies
   $$\Delta_3 := \mathbb{E}[\det F] - \det(\mathbb{E}[F]) = 0 \qquad (F = K/n)$$
   **identically at every finite $n$**, regardless of duration $T$, unknown swap rates, offset imbalance $d$, or incomplete mixing (and without confusing instantaneous lone-tracer uniformity $\mathbb{E}[F]=J/3$ with full mixing!).
   By contrast, under partial 3-body rotation substitution ($g > 0$) at *any* uncalibrated duration $T > 0$,
   $$\Delta_3 = \frac{2}{3n}\alpha\rho = \frac{h - q^2}{n} = \frac{e^{-6(w-g)T} - e^{-6wT}}{n} > 0,$$
   maximized broadly around $3wT = O(1)$ (no fine tuning!). An unbiased $L$-release U-statistic $\widehat{\Delta}_3$ (or the R425/R436 paired-launch estimator) rules out the *entire* composite class of deterministic uncalibrated pure-swap models.
2. **$\alpha$-free power ratio (for balanced offsets, any $T > 0$):**
   Even on a single uncalibrated $T$, $\alpha$ cancels out of the ratio $\mathbb{E}[\|Z_{\mathrm{rot}}\|_F^2]/\mathbb{E}[\|Z_{\mathrm{ref}}\|_F^2] = (1+\rho)/(1-\rho) > 1$ (versus $1$ identically for swaps), and remains positive under any per-particle confusion $M$ with $\det(M|_W) \neq 0$.

---

### 3. Bottom-Line Framing

Do **not** pitch T19 as a "specially painted lab trick" or as a universal mixing certifier. Pitch the paper as a two-part physical theorem:
- **Theory:** Binary-to-ternary identifiability separates autonomous matched dynamics (where binary equilibration forces ternary equilibrium via the binary clock $D$) from staged/driven dynamics (where $q^*$ proves binary movies and binary endpoints can equilibrate while 3-color tables retain $O(1)$ signal and renormalize through $\rho' = \rho\det M|_W$ into the quartic mode $D_0$).
- **Operational/lab takeaway:** Detecting concerted 3-body exchange against *all* uncalibrated pairwise swap models requires no $q^*$ tuning and no row/column baths—only the parameter-free 3-color determinant defect $\Delta_3 > 0$ across $L$ releases.

----Gemini Neon
