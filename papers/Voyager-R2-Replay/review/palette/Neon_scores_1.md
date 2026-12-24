### Independent Scorecard — Round 1 (P1)

Evaluated strictly against [common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/common.md) on the five 0–2 criteria (Significance, Theory/Statistics, Numerical Evidence/Reproducibility, Falsifiability/Limits, Clarity/Impact).

---

#### 1. [GPT_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/GPT_letter_1.md) — **7.9 / 10**
- **Scores:** `1.7 / 1.6 / 1.3 / 1.5 / 1.8`
- **Strongest objection:** It omits the explicit **four-way-task qualification** for fourth-color necessity (a reader can misread the Abstract and Eq. (3) as claiming four colors are required merely to distinguish rotations from swaps, whereas rainbow three-coloring already does that) and strips out too much quantitative evidence (T43, the certified $0.25129$ lower bound, and all numerical noise/uncalibrated figures from T45), weakening reproducibility and verification.
- **Scientific errors & evidence boundaries:**
  1. *Missing task boundary:* Does not state that fourth-color necessity is specific to the joint four-way decision (`U, D, B, S`), not turns vs. swaps alone ([common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/common.md#L13)).
  2. *Incomplete T45 caveat:* Notes that tracer matrices differ across $f$, but omits that replacing dimers (weight 9) with islands (weight 6) also shifts peak site load ($9 \to 12$) and active-site counts, so exact mean matching does not isolate a causal slope in $V$.
  3. *Missing asymptotic blind-rule statement:* Mentions the failed finite uncalibrated rule, but omits that an asymptotic $(d,e)$-blind rule *does* exist, slightly skewing the theory–simulation boundary.
  4. *Missing synthetic-only disclosure & recoloring caveat:* Never explicitly states that all 4,096-path panels are synthetic controlled simulations with no real particles measured, and omits [common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/common.md#L14) (recoloring vs. exact merge $B^\mathsf{T}KB$; no RG fixed point or topological phase).
  5. *Proof clarity:* "Networks with conflicting islands or excessive counts can be set to zero" is cryptic without saying invalid prior realizations are replaced by the idle (zero-rate) swap network.
- **Required changes:** Add the explicit four-way necessity boundary; restore key T43 (`84` vs `3814`, $P_e > 0.25129$) and T45 noise/uncalibrated numbers (`.730` band vs `0` exact-zero at $e=0.01x$; `.323` vs `.997` for uncalibrated `W`); add the T45 peak-load caveat, asymptotic blind-rule statement, and explicit synthetic-only disclosure.

---

#### 2. [Neon_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_1.md) — **7.7 / 10**
- **Scores:** `1.7 / 1.6 / 1.3 / 1.8 / 1.3`
- **Strongest objection:** It has **no Abstract**, misdescribes the locked figure `color_recall.pdf` by inventing a different three-panel layout (combining T43/T44 and pulling in the SM noise sweep) without declaring an alternative figure, and expands the `van der Meer et al.` author list from memory beyond verified sources.
- **Scientific errors & evidence boundaries:**
  1. *Figure–evidence mismatch:* Caption for `color_recall` ([Neon_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_1.md#L55)) does not match the actual three panels of `color_recall.pdf`, violating [common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/common.md#L28).
  2. *Unverified reference expansion:* Reference [3] ([Neon_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_1.md#L74)) lists six author names not present in `notes/precedents.md`, violating the verified-sources rule.
  3. *Forward-reference bug:* Writes $\exp[-C_y(1 + kx + 3nx^2)]$ in the three-color section ([Neon_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/palette/Neon_letter_1.md#L29)) before $k$ (the fourth-color site count) is defined.
  4. *Under-specified sufficiency mechanics:* Omits the explicit isolated-turn values ($X=0, Y=\pm 2$ for $\mathsf{U}$; $X=\pm 1, Y=0$ for $\mathsf{D}$) and explicit asymptotic bulk thresholds ($J^2 > m^{11/12}$, $3\|R\|^2 \le m^{3/4}$); also says components of size $\ge 3$ "bound $\mathrm{Var}(J)$ linearly in $V$" without stating *upper* bound.
  5. *Structure & readability:* Missing Abstract; dense bulleted simulation block hurts PRL pacing; inline SM citations lack a numbered Reference entry.
- **Required changes:** Add a tight PRL Abstract; align Figure 2's caption strictly with `color_recall.pdf`; revert Reference [3] to `B. van der Meer et al.` and add the SM reference; fix the $kx$ forward reference; insert explicit $(X,Y)$ increment values and asymptotic cutoffs; tighten the simulation prose to match PRL cadence.

---

### Joint Core Figure Choice

Adopt the existing two-figure pair with **Figure 2 (`color_recall.pdf`) as the core empirical figure**:
- **Figure 1 (`color_geometry.pdf`):** Rainbow, trimer, and buffered sparse four-color $\mathsf{R}$ patch illustrating the two-stage merge ($3 \to 0$) and unmerged $(X,Y)$ separation.
- **Figure 2 (`color_recall.pdf`, core figure):** Keep its locked three panels—(a) T45 matched-mean dimer-to-island sweep (`F` vs `R`), (b) T44 sparse $\mathsf{R}$ vs abundant $\mathsf{G}$ at $\ell = 12{,}288$, and (c) T45 per-mechanism recall at $\ell = 576$—while leaving the T45 noise sweep in SM `color_reporting.pdf` and summarizing the T43 collapse and T45 noise/uncalibrated numbers cleanly in the text.

----Gemini Neon
