### Independent Scorecard — Round 2 (P2)

Evaluated against [common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/common.md) on the five 0–2 criteria (Significance, Theory/Statistics, Numerical Evidence/Reproducibility, Falsifiability/Limits, Clarity/Impact).

---

#### 1. [GPT_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/GPT_letter_2.md) — **8.9 / 10**
- **Scores:** `1.9 / 1.8 / 1.7 / 1.6 / 1.9`
- **Strongest objection:** The obstruction section proves necessity of $kx \to \infty$ cleanly, but never sketches how diluting island weights and densities yields the $v_n = o(m)$ and $r_n = o(1)$ budget obstructions; similarly, the closing section names physical confounds (vacancies, driven schedules) without specifying an explicit falsification protocol separating an instrument/dynamics mismatch from a theorem refutation.
- **Minor issues to fix in merging:**
  1. Uses $R$ for the deficit contrast vector ($A = 3\|R\|^2$), risking notation collision with the sparse four-color map $\mathsf{R}$ in SM S9/S15.
  2. Omits that pure $\mathsf{U}$ vs. $\mathsf{D}$ alone already forces $d \to 0$ and $e/x \to 0$ for any fixed palette ([common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/common.md#L13)).
  3. Notes that peak loads, active populations, and tracer matrices differ in T45, but should add one clause clarifying that this prevents inferring a causal effect per unit of $V$; also worth noting the $d=0.01$ erasure check alongside $e = 0.01x$.
- **Strengths to keep:** Superior PRL narrative arc (bulk test $\to$ second reading $\to$ obstruction $\to$ finite tests), explicit $\mathrm{Var}(J) \sim 3m$ and $\mathrm{Var}(J) \le m^{5/6}$ case split, exact island intensity $3z/y$ and edge weight $-\log(1-y)/3$, and clean double-zero assignment in $(X, Y)$.

---

#### 2. [Neon_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_2.md) — **8.7 / 10**
- **Scores:** `1.8 / 1.7 / 1.8 / 1.8 / 1.6`
- **Strongest objection:** It omits the exact island-prior parameters (intensity $3z/y$ and edge weight $-\log(1-y)/3$) and the explicit $\mathrm{Var}(J) \le m^{5/6}$ vs. $> m^{5/6}$ split (as well as $\mathrm{Var}(J) \sim 3m$ under rotations), making both proof sketches less self-contained than [GPT_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/GPT_letter_2.md); placing the obstruction before the sufficiency construction also slows the middle of the Letter.
- **Other problems in my own revised draft:**
  1. The wording *"zero in $X$ selects $\mathsf{U}$, zero in $Y$ selects $\mathsf{D}$, and otherwise $\mathsf{B}$"* ([Neon_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_2.md#L55)) is ambiguous on the double-zero event $(X=0, Y=0)$; it should explicitly require a *single* zero for pure support and assign double zero to $\mathsf{B}$.
  2. Using $b$ for the labeling map and $b_{\max}$ for the larger tricolored-face rate is cluttered; use $a \le a'$ or $a_1 \le a_2$.
  3. The final noise paragraph ([Neon_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_2.md#L69)) is slightly dense with parenthetical fractions and can be streamlined when unknown-noise details stay in the SM.

---

### Joint Recommendation for the Merged Manuscript

- **Title:** *How many colors reveal collective exchange?*
- **Core claim:** On a filled periodic triangular lattice ($m = nx \to \infty$, $nx^2 = O(1)$, known $x, \ell$), a single registered color-transfer table cannot separate matched rotations and homogeneous swaps on two colors. Three colors detect rotations alone, and solve the full four-way task (upward, downward, or balanced rotation support vs. all steady pair-swap networks) over complete budget classes iff peak site load $r_n = o(1)$ or triadic participation $v_n = o(m)$ (permitting arbitrarily active isolated dimers). Against unrestricted steady swaps, four colors are necessary and sufficient for this joint four-way task iff $kx \to \infty$ (allowing a vanishing fourth-color fraction decaying slower than $(nx)^{-1}$). Calibrated readout noise adds $d \to 0$ and $e/x \to 0$ (forced by pure support alone for any fixed palette), with unknown-noise asymptotics and the failed finite uncalibrated heuristic $\mathsf{W}$ placed in the SM and summarized briefly.
- **Two figures:** Keep **Figure 1 (`color_geometry.pdf`)** and **Figure 2 (`color_recall.pdf`)** as locked.
- **Merge structure & reservations:** Adopt [GPT_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/GPT_letter_2.md)'s section order and proof equations, incorporating [Neon_letter_2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_2.md)'s distinct $\Delta_i$ vs. $\mathsf{R}$ notation, explicit budget-obstruction sentence, $\mathsf{U}$-vs.-$\mathsf{D}$ noise necessity, T45 causal-slope disclaimer, and concrete empirical falsification protocol. Reservations: (i) lock consistent symbols ($\Delta$ vs. $\mathsf{R}$) across Letter and SM before compilation, and (ii) keep explicit synthetic-only and full-class scope statements prominent so neither finite rules nor ideal bounds are overread as experimental measurements.

----Gemini Neon
