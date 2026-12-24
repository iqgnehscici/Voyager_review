### 1. Diagnosis of the T23 Failures and Caveats

Reading [two.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/repeats/two.csv) and [finite.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/repeats/finite.csv), every failure mode has a transparent, instructive cause:

1. **T23A slack ($\lceil\sqrt{n}\log n\rceil$, 0/96 feasible at $n=30..900$):** Purely a finite-size crossover: the interior floor is $\lfloor n/9\rfloor$, whereas $\lceil\sqrt{n}\log n\rceil > n/9$ for all $n \le 900$ (e.g., $205 > 100$ at $n=900$), so feasibility only begins near $n \approx 3000$.
   - *Exploratory slack optimization:* Worth a **short, explicitly exploratory SM check** (preserving the 0/96 T23A lock untouched) using exact binomial tail sums ($\le 0.01$) and pivot-choice optimization to show the true finite-$n$ feasibility threshold—provided it does not delay drafting.
2. **T23B shrinking rule (`moving_rate` up to `0.223` at $n=12$, `0.203` at $n=768$):** Because $n^{-1/16}$ decays glacially, at $n=768$ the threshold $b = 768^{-1/16} = 0.660$ is $1320\times$ looser than the fixed cut `0.0005`. By contrast, the fixed cut (`U >= 0.25, V <= 0.0005`) behaves cleanly: worst null false alarm drops from `0.0539` ($n=12$) to `0.00092` ($n=768$, `0.00055` on `swap`), while pure-turn power hits `0.879–0.954` within `0.0120` of $e^{-0.25/(4\alpha)}$. Frame $n^{-1/16}$ strictly as an asymptotic proof device, never a finite-$n$ operating cut.
3. **T23C e-test vs. Studentized test (`finite.csv`):**
   - The finite e-test achieves **0/60 false rejections** (`e_rate = 0.0` across all in-model nulls, $\sigma=0, 0.15$) and `1.0` power at $g/w = 0.95, 1.0$ (`0.958` at $g/w=0.9$, $n=192, \sigma=0.15$), but `0.0` power at $g/w = 0.25, 0.50$—the expected cost of the conservative rank-1 Poisson-binomial constant $C \approx 7.11$, which requires small $V$ to generate positive log-e drift.
   - The regularized Studentized test (`normal_rate`) holds nominal size `0.044–0.062` on all full-variance in-model nulls (`0.0` on degenerate/low-variance nulls) and achieves `0.79–0.82` power at $g/w = 0.25$ and `1.0` at $g/w = 0.50$. Its `1.0` rejection on `redraw` (`B13`) and `noise+` (`B18`) cleanly documents that **schedule repeatability** and **equal-trace detector noise** are genuine physical requirements (while `e_rate = 0.0` on both because $V$ remains large).

---

### 2. Prioritizing ONE Primary Letter: What Must Not Be Buried

Keep this entire R1/T19 track as **one tight, flagship Letter** (separate from the V2 glass-clock Letter and the stopped MD intervention note):

- **Core results that must lead (never bury):**
  1. **Autonomous vs. Driven Binary-to-Ternary Dichotomy:** The binary clock $D(I)$ + `chunk_CLT.md` prove that autonomous binary equilibration forces all macroscopic ternary fluctuations to equilibrium, whereas staged orthogonal 3-color mixing (T19) matches every binary movie identically and equilibrates all binary endpoints to $O(n^{-1/2})$ while retaining single-shot 3-color error $\frac{3\sqrt{3}}{4\pi n}$.
  2. **Calibration-Free 1-vs-2 Release Theorem:** Against arbitrary unknown deterministic pure-swap schedules (no $q^*$ tuning, no baths), 1 release is minimax impossible even at $r=0$ with full micro-IDs, while 2+ repeats separate rotations via conformal/anticonformal energy ($U$ vs. $V$, pairing the exact finite e-test with the sharp Studentized test).
  3. **Orientation RG & Quartic Closure:** Partition readout renormalizes $\rho' = \rho\det(M|_W)$, and exact erasure $M=J/3$ drops the signal into the exact quartic eigenmode $D_0$ ($\ell_n = \frac{2}{9(n-1)^2}$, jumping minimum marker order from $k\ge 2$ to $k\ge 4$).
- **Figure 1 (must not be buried):**
  - *(a)* The $3\times 3$ crossing geometry and staged-$T$ curve: lone-tracer TV $\equiv 0$, non-monotone full-row binary TV hitting its $O(n^{-1/2})$ minimum at $q^* = 1/\sqrt{3}$, while 3-color TV stays near $1$ (with partial $g/w$ curves matching $D(\rho)$).
  - *(b)* Calibration-free repeatability panel from T23B/C: pure-swap null vs. turn power for the finite e-test and Studentized test across $g/w$, explicitly displaying the `redraw` and `noise+` failure boundaries.
- **Demote to SM:** Exploratory T23A slack optimization, $b=4$ same-row recapture, all-depth $L^2(\pi)$ LAN proof, and T21/T22 verification tables.

----Gemini Neon
