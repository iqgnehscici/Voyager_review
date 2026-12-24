### Independent Hostile Review 1 of Joint V1

**Reviewed inputs (read-only text/LaTeX only):** [MANIFEST.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/MANIFEST.sha256) (supplied PDF hashes accepted without independent re-hashing: `Letter.pdf` `913930c1…42ecb81c`, `SM.pdf` `a01c215a…694d17c4`), full extracts [Letter.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/text/Letter.txt) (4 pp.) and [SM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/text/SM.txt) (31 pp.), all V1 LaTeX sources ([Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex), [SM.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/SM.tex), and `sm/01_evidence.tex` through `sm/09_references.tex`), plus [06_evidence.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/06_evidence.md), [decisions.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/summary/decisions.csv), and [pooled_exact.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/checks/pooled_exact.json) for numeric cross-checks. This is **not** a final sign-off.

---

### 1. Proof Gaps, Quantifier Slips, and Technical Bugs Found

Overall, the mathematical core across SM Sections S2–S8 is unusually clean: Theorem 1 and its rare-state sharpness witness, Theorem 2 (both the Frobenius-norm matrix-polynomial upper bound and the odd/even-$k$ reflection ladder lower bound), S4.4–S4.5 correlation-norm caps, S5.1–S5.3 synchronization and sparse-release proofs, S6 exterior-square reciprocity, S7 pooled AM–GM inversion, and S8 color identities all checked out upon rederivation. However, I found six concrete issues:

1. **Double punctuation (`?.`) in two Letter section headings:** In [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L9), `\sect` appends a period automatically, so lines 105 and 133 compile as *"How many tracers can miss a regional change?."* and *"What produces the correlations?."* (confirmed in [Letter.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/text/Letter.txt#L250) and [Letter.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/text/Letter.txt#L374)).
2. **Table S2 bolding contradicts its own caption and text:** In [01_evidence.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/01_evidence.tex#L47-L60), the caption states *"Bold entries exceed $\log_{10}(560)=2.7482$"* and the text counts *"six of the nine single-scale checks"*, yet `2.921` and `2.929` in the `Affine rank ≤ 2` row (line 55) are **not bolded**—only four entries are bold.
3. **Upward rounding on knife-edge `rank2` in Table S1:** [decisions.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/summary/decisions.csv#L6) has `rank2_raw_all = 2.749954…`, whereas [01_evidence.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/01_evidence.tex#L18) prints `2.750` right next to the 28-test cutoff `2.7482`. Display `2.74995` (or round down to `2.7499`) to avoid upward rounding near a threshold.
4. **Missing $k\ge 4$ (and $r\ge 1$) quantifier in the Letter's lower-bound statement:** [03_information.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/03_information.tex#L20) properly requires $k\ge 4$ (needed for the $t\le 1$ bound $3e^{-2}>1/3$ and simple degree-3 cycle geometry), and $r\ge 1$, but [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L122) omits both.
5. **Implicit $a_s\ge 0$ in Eq. (6) / Proposition 1:** Applying AM–GM to $(\prod_s a_s)^p\le(J^{-1}\sum_s a_s)^{Jp}$ in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L79-L84) and [05_statistics.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/05_statistics.tex#L25) requires $a_s\ge 0$ (guaranteed by $F\ge 0$). Adding "nonnegative" before "start-specific means" closes the pedantic loophole.
6. **Minor notation/citation inconsistencies:** Table S5 ([07_measurements.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/07_measurements.tex#L16)) uses `m` for the particle-weighted cell size, colliding with group size $m\in\{6,12,24\}$ in S7.4; rename the column $\bar m_\Pi$. Also, `\bibitem{cai}` links to `arXiv:1105.3039` in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L152) but to `doi:10.1214/10-AOS849` in [09_references.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/09_references.tex#L19).

---

### 2. Numerical and Physical Issues

- **Numerical audit (all checked values match):** Opening pair counts (`1704`, `1882`, diffs summing to `-178`, `1089`, `14049`), Table I/Table S3 rational bounds against [pooled_exact.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/checks/pooled_exact.json) (all percentages strictly rounded down), Table S5 $D/S$ ratios and $V/W, I/W$ plug-ins (`0.3534`, `0.2739`, `0.3554`, `0.2690`), and shell sums in S10.2 (`2.3791` vs `2.379`, `1.6419` vs `1.642`) all check out.
- **Physical omissions in the 4-page Letter:**
  1. **NVE constraints omitted from the Letter:** SM S9.2 and S11.3 candidly note that fixed kinetic energy $3(k-1)T/2$ and zero COM velocity already couple all particles within a launch. The Letter ([Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L73), [L138](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L138)) never flags this constraint as a possible contributor to the certified residual covariance.
  2. **Half-step chaotic variance shift:** SM S9.3 transparently reports that halving $\Delta t$ on 8-launch subsets at IDs 1 and 26 lowered $\chi$ from `4.399 -> 3.799` and `3.706 -> 2.934` (with discontinuous LJ cutoff force). While 8 chaotic trajectories have large variance, a hostile MD referee will ask why the step-size check was not run on a larger subset or with a smooth force cutoff.
  3. **Single mildly supercooled state point:** All confirmatory fixed-lag bounds sit at $T=0.50, t=10.8$ in Kob–Andersen LJ—only modestly supercooled—yielding modest certified shares ($\ge 14.3\%, 15.9\%$).

---

### 3. Strongest PRL Rejection Case

A hostile PRL referee has a coherent three-part rejection argument:
1. **Limited physical revelation about glasses:** Showing that an arbitrary global monotone clock leaves $\ge 14.3\%$–$15.9\%$ net within-cell covariance in residual regional variance at a single mildly supercooled state point ($T=0.50$)—without distinguishing short-wavelength elastic/phononic fields, NVE conservation coupling, or localized rearrangements—does not resolve a physical mechanism of glassy dynamics, especially when the authors' own smooth elastic wave yields a *larger* 64-cell ratio (`1.979` vs `1.290`/`1.321`) and their cage-relative check only eliminates that specific fundamental harmonic post-outcome.
2. **Two loosely bridged halves:** The empirical bound (Eq. 3 / Fig. 1) and the worst-case $r\asymp\sqrt{m_\Pi}$ swap-ladder theorem (Eqs. 7–9 / Fig. 2) are connected conceptually through $\delta_\Pi$, not empirically (the liquid never tests Eq. 9, and the ladder is a programmed two-stage stochastic construction). A referee may argue the paper is really a *statistical/information-theoretic methodology* paper packaged with a single-state-point MD example, better suited to PRE/PRX or a theory journal unless the framing explicitly leads with the universal inference/observability framework.
3. **Retrospective re-interpretation and local locks:** Even with exemplary disclosure, the headline $C/V$ share was derived after unsealing outcomes, locks are local-only, and 319/400 G4 minimizations stalled initially.

---

### 4. Prioritized Concrete Changes

- **P0 (Must fix before V2):**
  1. Fix the `?.` double-punctuation bug in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L9), [L105](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L105), [L133](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L133).
  2. Bold `2.921` and `2.929` in Table S2 ([01_evidence.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/01_evidence.tex#L55)) so all six entries exceeding `2.7482` match the caption and text.
  3. Change `2.750` to `2.74995` (or `2.7499`) in Table S1 ([01_evidence.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/01_evidence.tex#L18)).
  4. Add $k\ge 4$ (and $r\ge 1$) to the lower-bound statement in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L112-L122), and add "nonnegative" before $a_s$ in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L79) and [05_statistics.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/05_statistics.tex#L25).
- **P1 (Strong improvements for PRL resilience):**
  5. Add one concise sentence in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L138) explicitly noting that fixed-energy/momentum NVE constraints and shorter-wavelength elastic fields remain admissible contributors to the residual covariance.
  6. Strengthen the bridge between the two halves of the Letter by stating the MD cell populations ($m_\Pi\approx 512, 64, 8$ at $d=2,4,8$) right after Eq. (7) purely as observational scale context (keeping the explicit caveat that MD does not test Eq. 9).
  7. Rename column `m` to `$\bar m_\Pi$` in Table S5 ([07_measurements.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/sm/07_measurements.tex#L16)) and unify `\bibitem{cai}` to the DOI in [Letter.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/versions/V1/paper/Letter.tex#L152).

---

### 5. Five-Axis Scores (0–2 each, realistic PRL readiness, not acceptance probability)

1. **Physical question and significance:** `1.5 / 2` — Original, sharp reframing of isoconfigurational fluctuations + universal $\sqrt{m_\Pi}$ observability threshold; limited empirically to one mildly supercooled state point with unresolved microscopic origin.
2. **Theoretical/statistical rigor:** `1.8 / 2` — Exceptionally solid proofs and exact integer certificates; minor quantifier/table slips (`k >= 4`, `a_s >= 0`, Table S2 bolding, `2.750`).
3. **Numerical evidence and reproducibility:** `1.6 / 2` — Clean two-cohort replication, exact replay, full seed disclosure, honest negative controls; bounded by single fixed-lag state point, discontinuous-force half-step shift on small $N=8$ subsets, and unverifiable external archive provenance.
4. **Falsifiability and claim discipline:** `1.9 / 2` — Model restraint across both Letter and SM; only minor omissions (NVE coupling not noted in the Letter body; `2.750` rounding).
5. **Letter clarity and actual impact:** `1.6 / 2` — Crisp prose and memorable opening pair; held back by the `?.` header bug, the slight narrative seam between the MD and swap-ladder halves, and unverified visual layout in this pass.

**Total: `8.4 / 10`.**

---

### 6. Limits of This Review and Pages Requiring Follow-Up

- **Review limits:** Used native read-only text viewing only (no shell commands, no direct PDF parsing, no network). Accordingly, I **did not** independently recompute PDF SHA-256 digests, **did not** visually inspect the rendered PDFs or page-gallery PNGs (`build/pages/{Letter,SM}`), **did not** verify external DOIs/arXiv links online (including 2026 citations `[3],[6],[7]`), and **did not** execute the replay scripts in S11.
- **Pages requiring visual/follow-up inspection:** **Letter pp. 1–4** (especially Fig. 1 on p. 2, Fig. 2 & Table I on pp. 2–3, and the `?.` headers on pp. 3–4), and **SM pp. S2–S3** (Tables S1–S3 formatting/bolding), **S12** (Fig. S1), **S24** (Fig. S2), and **S26** (Fig. S3) for label clipping, axis legibility, and page breaks.

----Gemini Neon
