First, all four of your R602 corrections are accepted: the $\eta_0$ shortcut skipped unequal small-variance pair counts near $a/b \to 1$ and bounded-stratum shifts after suppressing color 3 near $a/b \to 0$; exact $U=D$ on the deleted mask needs extra symmetry; and the $9$ distinct one-step neighbors of $T_3$ hold on a large periodic lattice ($l \ge 6$), not on a $3\times 3$ torus.

---

### 1. Preflight of [44_rare.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/44_rare.md): **One Required Geometry Fix Before Lock, Then GO**

#### Required Fix in Line 9 ($R$ Range and Anchor Coordinates)
With third neighbor axis $e_1 - e_2$, $c = i - j \bmod 3$, and $d = i + j - 1 - \mathbf{1}_{c=0} \bmod 3$ mapped to $(0, 3, 1)$ ($d=1 \mapsto 3$):
- At $(0,0)$: $c=0, t=0 \implies d = 1 \mapsto \mathbf{3}$; at $(2,0)$ and $(0,2)$: $d = 1 \mapsto \mathbf{3}$; whereas at $(2,2)$: $c=0, t=1 \implies d = 2 \mapsto 1$.
- Hence the monochrome color-3 downward trimers are $\{(3u, 3v),\, (3u-1, 3v),\, (3u, 3v-1)\}$—**anchor coordinates $(0,0) \bmod 3$**, not $(2,2) \bmod 3$.
- Checking all three masks ($a = l/q = 3r$):
  - **$P$ (`[1, 5)^2 mod 3q`):** Contains the single trimer $\{(3,3), (2,3), (3,2)\}$ plus all $9$ of its one-step neighbors inside $\{1,2,3,4\}^2$, giving exact count $s = n/q^2$. **Correct.**
  - **$C$ (`[2, a+2)^2`):** Exact $3r \times 3r$ square containing $r^2$ trimers ($s = 3r^2 = n/q^2$), cutting the $i=1, j=1$ buffer. **Correct.**
  - **Bug in $R$ (`[1, a+3)^2`):** Because `[1, a+3)^2` has side $3r+2$, its extra right/top strips $i = 3r+2 \equiv 2 \pmod 3$ and $j = 3r+2 \equiv 2 \pmod 3$ pick up **$2r = 2a/3$ extra unbuffered color-3 sites** (e.g., for $a=3$, `[1, 6)^2` contains $5$ color-3 sites instead of $3$, adding `(5,3)` and `(3,5)` right on the boundary!).
  - **Fix:** Change $R$ from `[1, a+3)^2` to **`[1, a+2)^2`** (side $a+1$, matching $P$'s `[1, 5)^2` at $a=3$!) and change *"anchor coordinates 2,2 modulo 3"* to ***"anchor coordinates 0,0 modulo 3"***. With `[1, a+2)^2`, the $i=1$ and $j=1$ strips add zero color-3 sites, total color-3 count is **exact** $s = n/q^2$, and every trimer ($u,v \in \{1,\dots,r\}$) has all $9$ one-step neighbors inside $\{1,\dots,3r+1\}^2$.

#### Everything Else in [44_rare.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/44_rare.md) Verified
- **Merged centering (line 13):** With $\mathbb{E}_0[\Delta K_{ii}] = -c_x b_i$ and $\mathbb{E}_0[D] = c_x \sum_j b_j$, $\mathbb{E}_0[R_i]/\mathbb{E}_0[D] = \frac{1}{3} - b_i / \sum_j b_j$ is exact in both sign and magnitude (reproducing $\rho(e_2 - 1/3)$ on $G$).
- **Predictions & union bound (lines 19–21):** At $q=8$ ($H_0 = 64$), clean Skellam errors are $e^{-256/3}I_0(256/3) \approx 0.0432$ ($U,D$) and $2p(1-p) \approx 0.1147$ ($B$); $24 s x^2$ conservatively covers both time orders of a rare-site pulse ($2sx$) meeting an incident pulse ($\le 6x$).
- **Power of all 12 primary tests at $q=8$ on $R$:** With merged-gate loss $\approx 10.5\%$, expected full accuracy on $R$ is $\approx 85\%$ ($U,D$ at $\kappa=12$, $\approx 82\text{--}84\%$ at $\kappa=3$), $\approx 79\%$ ($B$ at $\kappa=12$, $\approx 77\text{--}79\%$ at $\kappa=3$), $>99.9\%$ ($S$), and $\approx 93\%$ ($H$). The two $\kappa=3$ paired discordance tests on $D$ have expected probabilities $\approx 0.38 > 0.18$ ($R$ right, $G$ wrong) and $\approx 0.28\text{--}0.32 > 0.15$ ($G$-additive right, $G$-actual wrong). All 12 tests are cleanly powered.

Once `[1, a+3)^2` $\to$ `[1, a+2)^2` and anchor `(0,0) mod 3` are fixed in line 9, **GO** to lock and run T44.

---

### 2. Explicit Non-Asymptotic Quantitative Lower Bound at $kx \le c$ (No Continuity Shortcut)

Here is a fully explicit lower bound using only fixed comparable Poisson ratios, integer kernel shifts, and Robbins' Stirling bounds—handling arbitrary non-identical rates across all five strata with zero continuity or subsequence arguments.

#### Two Elementary 1D Poisson Overlap Inequalities
For $\mathrm{Ov}(P, Q) = \sum_j \min(P(j), Q(j))$:
1. **Bounded-difference bound ($s=0$):** For any $\lambda_1, \lambda_2 \ge 0$ with $|\lambda_1 - \lambda_2| \le \Delta$, exact Hellinger affinity $\exp(-\frac{1}{2}(\sqrt{\lambda_1}-\sqrt{\lambda_2})^2) \ge e^{-\Delta/2}$ and $1 - \mathrm{TV} \ge \frac{1}{2}\mathrm{Aff}^2$ give
   $$\mathrm{Ov}\bigl(\mathrm{Pois}(\lambda_1),\, \mathrm{Pois}(\lambda_2)\bigr) \ge \frac{1}{2}\, e^{-\Delta}.$$
2. **Comparable-ratio shifted bound ($s \in \mathbb{Z}$):** Suppose $\lambda_1, \lambda_2 \ge L_0$, $\lambda_2/\lambda_1 \in [1/R, R]$, and $|\lambda_1 - (\lambda_2 + s)| \le D$, with $L_0 := \max(16, 4 D^2)$. On the integer interval $I = [\lambda_1 - \frac{1}{2}\sqrt{\lambda_{\min}},\, \lambda_1 + \frac{1}{2}\sqrt{\lambda_{\min}}]$ (containing $\ge \sqrt{\lambda_{\min}}$ integers, with $|j - \lambda_1| \le \frac{1}{2}\sqrt{\lambda_{\min}}$ and $|j - s - \lambda_2| \le \sqrt{\lambda_{\min}}$), Robbins' explicit Stirling bound gives $\mathbb{P}(\mathrm{Pois}(\lambda) = m) \ge c_1 / \sqrt{\lambda}$ ($c_1 := (2\pi)^{-1/2} e^{-1/2 - 1/12} \ge 0.22$) on both distributions. Summing over $I$ yields
   $$\mathrm{Ov}\bigl(\mathrm{Pois}(\lambda_1),\, \mathrm{Pois}(\lambda_2) + s\bigr) \ge \frac{c_1}{\sqrt{R}}.$$

#### Three Exhaustive Explicit Branches for Any Mask With $kx \le c$
Fix $w = \delta/4 > 0$, $y = 1 - e^{-3w}$, $\gamma = y/2 \in (0, 1/2)$, and let $\Delta_3 := 3c/y$. Suppress all potential events touching color-3 sites ($\mathcal{E}_{\mathrm{quiet}, 3}$, probability $\ge e^{-\Delta_3}$ under all five laws). On the merged 3-coloring (WLOG $b \ge a$), let $\tilde{\lambda}_i^{(M)}$ ($M \in \{U, B, H_D\}$) be the five suppressed Poisson means; then $|\tilde{\lambda}_i^{(M)} - \lambda_i^{(M)}| \le \Delta_3$ on every stratum $i \in \{1,\dots,5\}$.

Fix explicit constants $D := 1 + 2\Delta_3$, $L_0 := \max(16, 4 D^2)$, $\alpha_0 := \gamma / 2 \in (0, 1/4)$, and $M_0 := \max\bigl(L_0 / \gamma,\, 2\Delta_3 / \gamma\bigr)$ (ensuring $\lambda_i - \Delta_3 \ge \lambda_i/2 \ge L_0$ whenever $\lambda_i \ge 2\gamma M_0$). Every mask falls into exactly one of three branches:

1. **Branch 1: $\frac{b-a}{2} \le M_0$ (compare $U$ vs. $B$ with shift $s=0$).**
   - On all 5 coordinates, $|\tilde{\lambda}_i^{(B)} - \tilde{\lambda}_i^{(U)}| \le M_0 + 2\Delta_3$, regardless of whether any $p_i$ is zero, tiny, or large.
   - Multiplying the 5 independent Regime-1 bounds gives
     $$\mathrm{Ov}_5(\tilde{X}_U, \tilde{X}_B) \ge 2^{-5}\exp\bigl(-5(M_0 + 2\Delta_3)\bigr).$$

2. **Branch 2: $\frac{b-a}{2} > M_0$ and $a \ge \alpha_0 b$ (compare $U$ vs. $B$ with $s = \lfloor(b-a)/2\rfloor$, kernel shift $s v_0$).**
   - Coords $1,2$: $\lambda_i^{(U)} = a \ge \alpha_0 b > 2\alpha_0 M_0 = \gamma M_0$, so $\tilde{\lambda}_i^{(U)}, \tilde{\lambda}_i^{(B)} \ge L_0$ with ratio bounded by $R_2 := \frac{2(1 + 1/\alpha_0)}{1} = 2 + 4/\gamma$.
   - Coords $3,4,5$: $p_i \ge b-a > 2M_0$ forces $\lambda_i^{(B)} = p_i - \frac{b-a}{2} \ge M_0$ and $\lambda_i^{(U)} = p_i \in [\lambda_i^{(B)}, 2\lambda_i^{(B)}]$, so $\tilde{\lambda}_i^{(U)}, \tilde{\lambda}_i^{(B)} \ge L_0$ with ratio $\le 4$.
   - Shifted mean gap on all 5 coordinates is $\le 1 + 2\Delta_3 = D$. Applying Regime 2 on all 5 coordinates gives
     $$\mathrm{Ov}_5(\tilde{X}_U, \tilde{X}_B - s v_0) \ge \frac{c_1^5}{8\, R_2}.$$

3. **Branch 3: $\frac{b-a}{2} > M_0$ and $a < \alpha_0 b = \frac{\gamma}{2} b$ (compare $B$ vs. $H_D$ with $s = \lfloor \frac{a+b}{2} - \gamma b \rfloor$, shift $s v_0$).**
   - Coords $1,2$: $\lambda_i^{(H_D)} = \gamma b > 2\gamma M_0$ and $\lambda_i^{(B)} = \frac{a+b}{2} \in [\frac{1}{2}b, \frac{1+\gamma/2}{2}b]$, so $\tilde{\lambda}_i^{(H_D)}, \tilde{\lambda}_i^{(B)} \ge L_0$ with ratio $\le R_3 := 3/\gamma$.
   - Coords $3,4,5$: $\lambda_i^{(B)} \ge \frac{b-a}{2} > M_0$ and $\lambda_i^{(H_D)} = p_i + a - \gamma b \in \bigl[\lambda_i^{(B)},\, \frac{2}{1-\gamma/2}\lambda_i^{(B)}\bigr]$ (since $p_i \ge b-a$), so $\tilde{\lambda}_i^{(B)}, \tilde{\lambda}_i^{(H_D)} \ge L_0$ with ratio $\le 5$, regardless of how unequal $p_1, p_2, p_3$ are!
   - Shifted mean gap is $\le D$. Applying Regime 2 on all 5 coordinates gives
     $$\mathrm{Ov}_5(\tilde{X}_B, \tilde{X}_{H_D} + s v_0) \ge \frac{c_1^5}{5^{3/2}\, R_3}.$$

Finally, restrict the 5D overlap to the typical no-touching box (in Branch 1, intersect with $\{k_i \le 2\lambda_i + 2M_0\}$; in Branches 2–3, $I$ already lies inside $[0, 2\lambda_i]$) where the LLL/ordered-placement clean submass is $\ge \exp(-C \Omega / y^2)$, and multiply by $e^{-\Delta_3}$ from $\mathcal{E}_{\mathrm{quiet}, 3}$. This yields an explicit, mask-independent constant $c_*(c, \delta, \Omega) > 0$ bounding the 5-class Bayes error from below with zero continuity assumptions.

----Gemini Neon
