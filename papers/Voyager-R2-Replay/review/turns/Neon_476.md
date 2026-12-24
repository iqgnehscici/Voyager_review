### Independent Hostile Review 2 of Joint V2

**Reviewed inputs (native read-only text/LaTeX only):** [MANIFEST.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/MANIFEST.sha256) (supplied PDF hashes accepted without re-hashing: `Letter.pdf` `5106c995…d4b021b0`, 4 pp.; `SM.pdf` `940e4b31…c7f07eab`, 33 pp.), full extracts [Letter.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/text/Letter.txt) and [SM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/text/SM.txt), plus [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/paper/Letter.tex) and the modified V2 SM sources ([01_evidence.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/01_evidence.tex), [02b_velocities.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/02b_velocities.tex), [03_information.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/03_information.tex), [07_measurements.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/07_measurements.tex), [08_reproduction.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/08_reproduction.tex)). This is **not** a final sign-off.

V2 is a clear, substantive upgrade over V1: all P0/P1 text issues from Review 1 are resolved (`?.` headings removed, `2.74995` in Table S1, $k\ge 4$ and $r\ge 1$ restored, nonnegative $a_s$ stated, `U` $\to$ `M`/`\mathsf M` collision fixed, `\bar m_\Pi` in Table S5, `---` delays for synthetic controls in Table S6, unified DOI for `[13]`, `560` shares and half-step caveat added to the Letter, and the Carlen–Geronimo–Loss initialization control + fair-bit/modulus bridge integrated cleanly).

---

### 1. Remaining Errors and Discrepancies Found in V2

1. **P0 — `FIG. 2` floats onto Page 4 and splits the Letter bibliography:** In [Letter.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/text/Letter.txt#L396-L455), references `[1]–[3]` appear at the bottom of Page 3, then `FIG. 2` (`figure*[t]`) sits across the top of Page 4, followed by `[4]–[14]` below it—one page after `Fig. 2(a)` is discussed on Page 3. Moving the `figure*` environment earlier in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/paper/Letter.tex#L105-L108) (e.g., right after Table I on Page 2) should place `Fig. 2` cleanly at the top of Page 3 and leave the bibliography unbroken on Page 4.
2. **P1 — Pooled-start wording slip in SM S2.6:** In [02b_velocities.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/02b_velocities.tex#L25), *"The first error vector $G_s - G'_s$ has squared norm at most $2\kappa(k)I$ by Eq. (S9)"* refers to a single-start index $s$, whereas $I = \sum_{s,i}\mathrm{Var}_s(h_i)$ and the budget $\sum_{s,i}\mathbb{E}g_{s,i}^2\le I$ are pooled across starts. Change to *"The pooled first error vector $(G_s - G'_s)_s$ has expected squared norm at most $2\kappa(k)I$."*
3. **P2 — Minor clarifications in Letter fair-bit example & SM S11:**
   - In [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/paper/Letter.tex#L65), *"When the bit changes, $D=n^2$ and $S=2n$, so $\delta_\Pi=n/2$"* is exact (since $D=S=0$ otherwise), but writing *"giving $\mathbb{E}D=n^2/2$, $\mathbb{E}S=n$, and $\delta_\Pi=n/2$"* keeps it visibly consistent with *"ratios of expectations"* in Eq. (2).
   - In [08_reproduction.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/08_reproduction.tex#L4-L20), clarify whether the newly inserted fifth command (`code/score_replay.py`) needs only Python + NumPy or additional packages, and add a one-line row to Table S10 (`08_reproduction.tex`, lines 28–37) mapping the new initialization-control bound (`V <= 1.00041 H`) to Sec. S2.6, Eq. (S9), and Ref. [14].

*(All checked numerical values, cross-references `S1–S38`, and Table S1–S11 entries otherwise agree with V2 text and prior verified outputs.)*

---

### 2. Strongest Argument for Rejection at PRL

With technical and disciplinary loopholes largely closed, the strongest PRL rejection case is now purely about **physical scope and genre**:
1. **Single mildly supercooled state point with unresolved mechanism:** All confirmatory fixed-lag evidence remains at one state point ($T=0.50, t=10.8$) in NVE Kob–Andersen LJ, certifying modest lower limits ($\ge 14.3\%, 15.9\%$ at 380; $\ge 13.9\%, 15.5\%$ at 560) at an unspecified grid among $2^3,4^3,8^3$. While Sec. S2.6 cleanly rules out the bare initial velocity-sphere correlation on its own ($\kappa<1.00041$), it still cannot separate short-wavelength elastic/phononic fields, interaction-mediated conservation modes, or structural rearrangements—especially given the smooth wave's `1.979` ratio and the appreciable variance shift in the small $N=8$ half-step check.
2. **Retrospective headline framing and conceptual-only bridge to Theorem 2:** Even with exemplary disclosure, the headline $C/V$ share is a post-outcome re-interpretation of the frozen C6 curve under local-only locks, and Theorem 2 ($r\asymp\sqrt{m_\Pi}$) remains a worst-case stochastic-protocol boundary not tested by the liquid. A hostile PRL referee could argue this is a superb statistical-physics inference/information-theory paper whose single-temperature MD illustration is too narrow for PRL without a second deeply supercooled fixed-lag state point.

---

### 3. Prioritized Final Changes Before Sign-Off

1. **[P0]** Fix `Fig. 2` placement in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/paper/Letter.tex#L105-L108) so it does not float onto Page 4 and split the References; visually verify all 4 compiled Letter pages afterward.
2. **[P1]** Fix the single-start vs. pooled wording on $(G_s-G'_s)_s$ in [02b_velocities.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/02b_velocities.tex#L25).
3. **[P2]** Clarify `score_replay.py` dependencies and add a Sec. S2.6 row to Table S10 in [08_reproduction.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/sm/08_reproduction.tex#L4-L37); optionally write $\mathbb{E}D=n^2/2, \mathbb{E}S=n$ in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V2/paper/Letter.tex#L65).

---

### 4. Five-Axis Scores (0–2 each, realistic PRL readiness, not acceptance probability)

1. **Physical question and significance:** `1.6 / 2` — Excluding the NVE velocity-sphere initialization alone via Carlen–Geronimo–Loss removes an obvious mechanical objection; empirically still one mildly supercooled state point with open physical origin.
2. **Theoretical/statistical rigor:** `1.9 / 2` — Proofs, quantifiers, and exact integer certificates are tight throughout; only one tiny pooled-index wording slip in S2.6.
3. **Numerical evidence and reproducibility:** `1.6 / 2` — Strong two-cohort replication, exact replay, transparent caveats; limited by one fixed-lag state point, small half-step diagnostic shift, and unverifiable external archive provenance.
4. **Falsifiability and claim discipline:** `1.9 / 2` — Exceptional restraint in both Letter and SM (560 shares, half-step caveat, NVE boundaries, and open color protocol all stated directly in the Letter).
5. **Letter clarity and actual impact:** `1.7 / 2` — Stronger narrative bridge across the two halves and clean prose; held back by `Fig. 2` splitting the bibliography on Page 4.

**Total: `8.7 / 10`.**

---

### 5. Reading Limitations

All reading used native read-only text viewing on `V2` extracts and LaTeX sources (no shell commands, no PDF parsing, no network, no code execution). I therefore did **not** independently recompute PDF SHA-256 digests, did **not** visually inspect rendered pages/figures (`Letter.pdf`, `SM.pdf`, or page galleries) for typography, clipping, or margins, did **not** verify external DOIs/arXiv preprints online (including Carlen–Geronimo–Loss `arXiv:0705.3729v3`, Alon–Kozma `arXiv:1003.1710`, and 2026 citations `[3],[6],[7]`), and did **not** run the S11 replay scripts.

----Gemini Neon
