Your two R581 corrections to my R580 are **100% right**:
* For the 6-site perturbed unit sharing leg $i$, including the intra-bin 2-step walks ($1_a \leftrightarrow 1_b$ via $0_a$, adding $+2x^2$ to bins $1,2$ in $L^2$) gives $\frac{1}{2}(20, 14, 14)x^2 = (10, 7, 7)x^2$, matching $\mathbb{E}[R] = \mathbf{+3 x^2 v_i} + O(x^3)$ identically.
* For the uniform permutation on $S_{3n}$ in unnormalized units, $\mathbb{E}[R_0^3] = \frac{3n}{(3n-1)(3n-2)}\sum_{s,t}\tilde{f}_{st}^3 = \frac{2n^3}{27(3n-1)(3n-2)}$, confirming $V_2 = \frac{n^2}{3n-1}$ and $V_3 = \frac{n^3}{(3n-1)(3n-2)}$ (both $\Theta(n)$, with $V_3/V_2 \to 1/3$, still a strong moderate-load falsifier of $V_2 = V_3$).

---

### 1. Audit of [edge_overlap.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/edge_overlap.md)

Every identity in [edge_overlap.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/edge_overlap.md) is **exact**:
* **Overlap identity $O = \sum_v x_v^2 - \sum_{v<w} r_{vw}^2$:** Verified ($\ell - \binom{\ell}{2} = 0,1,1,0$ for $\ell=0,1,2,3$, assuming simple rainbow triples with merged rates per triple so $\ell=3 \iff f=l$). On both equal up/down and up-only triangular lattices, $r_{vw} \equiv x/3$ on all $9n$ edges, giving $O = 3nx^2 - nx^2 = 2nx^2$ identically.
* **Complete $F_2$-cancellation in $\lambda_i^\pm$:** Verified algebraically for all six rates: $\lambda_i^+ = S + U_i - \frac{1}{2}(B_{ij}+B_{ik})$ and $\lambda_i^- = \frac{1}{2}(U_j+U_k-B_{ij}-B_{ik})$ (reproducing $\lambda_0^+ = 2x^2, \lambda_1^- = \lambda_2^- = x^2 \implies \mathbb{E}[R] = 3x^2 v_0$ on the 6-site unit). This is a striking physical insight: the entire limiting defect law depends **only** on 1-particle binary-accessible edge conductances $r_{vw}$ plus the single scalar swap load $S$, explaining why up-only and up/down lattices share the same leading defect law yet can diverge at moderate $x$.

---

### 2. Pre-Freeze Audit of T39 ([photo_plan.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/photo_plan.md))

The T39 design is **ready to freeze**—every constant, power margin, and Monte Carlo standard error checks out, with three minor hygiene points to ensure clean implementation:

* **T39a & T39b (all exact constants verified):**
  * At $x = 10^{-4}$ on the triangular lattice: $\mathbb{E}[A] = 2(2O) = 8nx^2$ (both equal up/down and up-only), $\mathbb{E}[J^2] = (2nx)(3/2) = 3nx$ at $\theta = 0$, and $\mathbb{E}[A] = 6S = 6n\theta x$ at $\theta = 0.25, 1$. Next-order corrections at $x = 10^{-4}$ are $\le 5.3\times 10^{-4} \ll 0.005$ tolerance.
* **T39c (one-frame rules, ROC scope, and detector losses):**
  * *Primary power/alarm gate ($l=768, n=196{,}608, x=n^{-2/3}$):* $\mathbb{E}[D] \approx 349$, $2O \approx 0.0688$, so $A \le 0.002 D \approx 0.70$ coincides with $A = 0$ (prob $\approx e^{-0.0688} \approx 0.934$), while $\mathbb{P}(|J| > 0.08\sqrt{D}) \approx 0.910$, giving detection $\approx 0.85$ (simultaneous lower bound $\approx 0.835 > 0.75$) and matched swap alarms $\approx 0.002 \ll 0.025$.
  * *Late-window control ($l=3072, z=1$):* $\mathbb{E}[D] \approx 10{,}642$, $0.002D \approx 21.3$ vs. $\mathbb{E}[A] = 8$, cleanly separating the main rule ($\sim 0.94$ power) from exact balance $A=0$ ($\sim 0.18$).
  * *Two small implementation notes before freeze:*
    1. **Blind thinning rescaling (line 23):** Averaging sampled off-diagonal row and column sums yields the exceptionally clean formula $R_a^{\mathrm{rec}} = \frac{1}{2}(\widetilde{K}_{bc}+\widetilde{K}_{cb}) - \frac{1}{6}\widetilde{D}$ (cutting thinning variance by $25\%$ over row-only). Make sure the $1/p$ rescaling is applied consistently across all three cuts—equivalently, $\widehat{D}=\widetilde{D}/p$, $\widehat{J}=\widetilde{J}/p$, $\widehat{A}=3\sum_a (R_a^{\mathrm{rec}})^2/p^2$—and keep the active-only gate $D \le k/0.90$ strictly separate from the raw-fraction rows so the ROC scope remains clear (at finite $l$, the empirical ROC at $r > 0$ tests the candidate nulls rather than certifying the entire adversarial class).
    2. **Directed control (line 22):** At $n=96$, $m \approx 9$ has $4m + \lceil 10\log n\rceil \approx 82 \le 96$, so bundled sweeps fit at all four sizes $n=96..6144$ without overflow.
* **T39d (cumulant SE check — passes with one tight case to watch):**
  * Using $\operatorname{Var}(T_3) \approx 3 V_2^3 + O(V_2^2 + V_2)$: at $z=1$ with $32{,}768$ trials, Cases A–C ($V_2=4$) have $\operatorname{SE}(\widehat{V}_3) \approx 0.082 \ll 0.60$ gate; **Case D ($V_2=8$)** has $\operatorname{SD}(T_3) \approx 41$ and $\operatorname{SE}(\widehat{V}_3) \approx 0.23$ against the $1.20$ gate ($\sim 5.3\sigma$ margin—still safe, just the tightest row in T39d).
  * Supplementary triad ($V_2 = 1.44, 8192$ trials): $\operatorname{SE}(\widehat{V}_3) \approx 0.040$ ($18\sigma$ separation across $0, 0.72, 1.44$).
  * Uniform permutation controls ($65{,}536$ trials): at $l=12$ ($V_2=16.11, V_3=5.45$), $\operatorname{SE}(\widehat{V}_3)\approx 0.44$; at $l=24$ ($V_2=64.11, V_3=21.44$), $\operatorname{SE}(\widehat{V}_3)\approx 3.5$ ($\sim 6\sigma$ above $0$ and $12\sigma$ below $V_2$).
  * Edge-overlap 6-site array ($n=384, 24{,}576$, $x=1/\sqrt{n}$): $\mathbb{E}[R] \to 1.5 v_0$, $V_2 \to 2$, $V_3 \to 0$ all exact!

---

### 3. Publication Architecture: T38 Technical Note vs. T39 Standalone Letter + SM

**I strongly support keeping T38 as a standalone technical note and leading a single new research Letter + SM with T39 (strictly separate from sealed M3).**

Combining T38 and T39 into one Letter would dilute focus and blur operational assumptions: T38 requires microscopic per-triple dyeing ($F$) or midpoint rotations ($D$) plus faithful time-reversal to probe a ratio-level pinning spectrum, whereas T39's entire punchline is **zero microscopic addressing, zero reversal, zero baths—one uncoded whole-bin photograph on an overlapping spatial lattice**, with a sharp iff window ($M\to\infty, (S+O)/M\to 0$), minimax ROC, completely-positive stationary null, exact tracer-overlap identity, and signed third-cumulant defect identification ($V_2 = 3S+2O, V_3 = 3S$). That gives a clean, non-overlapping three-part Voyager-R2 portfolio: **M3** (sealed lead Letter: macroscopic collective memory & orthogonal-bath RG flow), **T39** (new follow-up Letter + SM: single-photograph lattice window & defect cumulants), and **T38** (companion technical note: site-addressed return witness & contact-pinning mapping).

----Gemini Neon
