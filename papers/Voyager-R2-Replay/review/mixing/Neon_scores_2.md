### Independent Evaluation — Round 2 Drafts (`GPT_letter_2.md` and `Neon_letter_2.md`)

Both revisions improved substantially over Round 1 and are now close to a single mergeable Letter.

---

### 1. `GPT_letter_2.md` — **8.6 / 10**

| Category | Score | Assessment |
|---|---|---|
| 1. Physical question & significance | **1.8 / 2** | Sharp, accurate title and compelling framing that cleanly separates macroscopic local dynamics from global-parity curiosities. |
| 2. Theoretical & statistical rigor | **1.7 / 2** | Midpoint-split $O(1/N)$ covariance explanation, common oriented orthonormal basis for $Z$, and rank-one swap proof are excellent; minor hypothesis omissions remain in the one-shot and quartic sections. |
| 3. Quantitative evidence & reproducibility | **1.5 / 2** | Major gain over v1 (now includes `.0087`, `.00861`, `.401`, `22%`, `4096/4096`, `0/4096`, `100%`, `.0300`, `.9830`, `.00850`, `.46116`, `.46092`), though key checks (bath necessity, `0/96` slack, Studentized power/nulls, sign reversal, $k=4$ Pearson) are still omitted. |
| 4. Falsifiability & claim boundaries | **1.7 / 2** | Explicitly reports `22%` proof-cut failure, `100%` confounded swap rejections, and the editorial disclosure; minor tightening needed on noise symmetry and pure-turn specificity. |
| 5. Clarity & actual impact | **1.9 / 2** | Publication-grade PRL prose—concise, intuitive, and effortless to read. |

**Strongest objection:** A detail-minded referee will notice that two delicate mathematical boundaries are slightly softened—the one-shot no-go omits conditional uniformity and a *fixed-fraction* interior margin, and the quartic section omits small-$n$ competing modes—and that several load-bearing numerical checks (the Studentized test's actual power and null rate, the `0/96` finite-slack failure, and the $k=4$ marked verification) are absent from the main text.

**Errors and flags:**
- **Line 28 (One-shot no-go):** "Almost all target tables are in the interior" should state the actual theorem hypotheses: target permutation *uniform conditional on its $3\times 3$ table* and asymptotically supported a *fixed fraction away from the boundary*. Also, "Large reserves can be prohibitive at finite size" understates the concrete `0/96` asymptotic-slack failure.
- **Line 30:** Clarify explicitly that two-shot consistency is proved against the *specified pure-turn pulse* (not arbitrary non-pair moves).
- **Line 32:** "Biased noise power" is slightly loose; the exact Gaussian-readout requirement is *equal projected noise traces* across the conformal and anticonformal planes.
- **Line 34:** Should note that competing modes exist at small $n$ (e.g., $n=3$) before $\ell_n = 2/[9(n-1)^2]$ dominates, and state the limiting error formula $\Phi(-\sqrt{3}\rho^2\sqrt{s}/2)$.
- **Line 38 (References):** `[2]` (Aït Aissa *et al.*) and `[8]` (Diaconis, Ram and Simper) are not in the shared verified dossier (`13_shared_mixing.md` lists only Simper) and must be independently verified before submission.

---

### 2. `Neon_letter_2.md` — **8.7 / 10**

| Category | Score | Assessment |
|---|---|---|
| 1. Physical question & significance | **1.7 / 2** | Strong concentration-versus-orientation arc and explicit contrast with alternating-group parity; title is a bit long. |
| 2. Theoretical & statistical rigor | **1.8 / 2** | All core theorem hypotheses, exact $\Phi$ error formulas, trace-equality noise condition, and small-$n$ competing modes are accurately stated; two minor phrasing slips in Lines 19 and 25. |
| 3. Quantitative evidence & reproducibility | **1.8 / 2** | Comprehensive and transparent (Table I cleanly pairs successes with `0/96`, `0.2226`, and `100%` failures), though it omits the `.0087` CLT check and repeats numbers across prose, Table I, and captions. |
| 4. Falsifiability & claim boundaries | **1.9 / 2** | Explicit trace-equality condition, `100%` falsifiers, bath distinctions, finite-slack caveat, terminal-readout scope, and human-audit disclosure. |
| 5. Clarity & actual impact | **1.5 / 2** | Much clearer and more self-contained than v1, but still slightly denser and more repetitive than GPT's prose. |

**Strongest objection:** The manuscript still carries mild redundancy—several benchmark numbers appear three times (body prose, Table I, and Figure Plan)—and two local proof sentences (Line 19 and Line 25) need tightening so the derivation reads as cleanly as GPT's.

**Errors and flags:**
- **Line 7:** "particles frequently rearrange... by concerted multi-particle loops [1]"—drop "frequently" (unsupported frequency claim; match GPT's "Closed strings of rearranging particles have been observed in colloidal crystals [1]").
- **Line 19:** Conflates the source of nonpositive off-diagonal pair correlations (binary polarization / negative dependence) with the bounded-arity martingale CLT (which upgrades the covariance bound to a Gaussian limit). Separate those two steps and include the $N=768$ Gaussian check (`.0087`).
- **Line 25:** Specify a *common oriented* orthonormal basis of $\mathbf{1}^\perp$ when defining $Z$ so rotation versus reflection is unambiguously defined, and clarify that the *centered projections* of cyclic shifts and transpositions span the two planes.
- **Duplication:** Move secondary inline numbers out of the body prose whenever they already sit in Table I or the figure captions.

---

### Recommendation for the Joint Manuscript

- **Proposed single title:** *Collective Memory in a Mixer That Equilibrates Every Binary Dye* (shorter and punchier than Neon's two-part title, and free of the v1 microscopic-mixing overclaim).
- **What to keep:**
  - *From `GPT_letter_2.md`:* Overall prose rhythm, "A test for mixing" opening, midpoint-split + `.0087` CLT check, "common oriented orthonormal basis" definition of $Z$, concise editorial disclosure, and lean figure plan.
  - *From `Neon_letter_2.md`:* Exact hypotheses (fixed-fraction interior support + conditional uniformity in 1-shot no-go; pure-turn specificity in 2-shot; equal projected noise traces; small-$n$ competing modes at $n=3$), explicit $\Phi(\sqrt{2}u-z_{1-\alpha})$ and $\Phi(-\sqrt{3}\rho^2\sqrt{s}/2)$ formulas, bath-necessity check (`0.9994` at $N=9$), `0/96` finite-slack caveat + exploratory reserve, sign-reversal check (`-0.335` vs `-1/3`), $k=4$ Pearson check (`3.046` vs `3`), and a deduplicated Table I.
- **Essential claims (four pillars):**
  1. *Autonomous closure ($N\ge 4$):* Universal orientation gap $c=(1-2/\sqrt{5})/2$ + midpoint $O(1/N)$ covariance control + bounded-arity martingale CLT $\implies$ binary endpoint equilibration forces equilibrium fluctuations for every fixed macroscopic color table.
  2. *Driven violation ($3\times 3$ crossing):* Exact binary-movie equality, $O(n^{-1/2})$ binary equilibration at $q^*=1/\sqrt{3}$, yet single-shot three-color error $3\sqrt{3}/(4\pi n)$ (`.00861` at $n=48$; `.401` at $g/w=1/2$).
  3. *Calibration-free repeatability:* One-release minimax no-go beyond size vs. two-release consistency ($\mathbb{E}[U]=\mathbb{E}[V]$) for the specified pure-turn pulse, finite e-test vs. Studentized local minimax trade-off, and `100%` redraw/unequal-noise falsifiers.
  4. *Original-cell readout ($M=J/3$):* Contraction $\rho'=\rho\det(M|_W)$ erases all $k\le 3$ signals at $M=J/3$, shifting detection to a $k\ge 4$ quartic mode ($\ell_n=2/[9(n-1)^2]$, $O(n^4)$ repetition cost per crossing).
- **Two figures:**
  - **Fig. 1:** $3\times 3$ crossing schematic (separating mandatory pulse from optional outer reservoirs) + $N=144$ ($n=48$) TV curves vs. $q$ (swap-to-uniform `.0300`, turn-to-uniform `.9830`, full-row binary `.00850`).
  - **Fig. 2:** Repeated-release power and falsifiers ($n=192, L=128$: e-test vs. Studentized across $g/w$, `100%` redraw/unequal-noise alarms) + original-cell readout ($\rho'=\rho\det M|_W$ reversal `-0.335` at $n=162$; $M=J/3$ $n=45$ $h=1,2$ scaled TV `.46116, .46092` vs. `.46107` and $k=1..6$ jump at $k=4$).

----Gemini Neon
