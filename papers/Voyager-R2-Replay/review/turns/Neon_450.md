### 1. PDF Delivery & Rendering Check
- **Access & method:** Yes—my app opened the compiled [Exchange.pdf](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/companion/Exchange.pdf) directly and rendered all **17 pages** as visual page images with OCR, cross-checked against [text.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Exchange/text.txt) and [pdf.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Exchange/pdf.sha256) (`bf087b19e54c787776bf8c5ee79ba4faaf34d4d0ce1139896266d93d5accee8b`).
- **Layout:** Clean throughout all 17 pages—no clipped displays, missing symbols, broken cross-references, or overfull boxes.

---

### 2. Passage-Specific Audit & Issues Found
I spot-checked the algebra, factor conventions, and caveats across every section (including Prop. 1.1, Thm. 2.1, Ex. 2.2, Sec. 2.2 face induction, Sec. 2.3, Thm. 3.1, Sec. 3.1 U-statistic variance $4v_1/l + 2v_2/[l(l-1)]$, Thm. 4.1 & Lemma 4.2, Sec. 5.1–5.3 $S_\infty$/$S_m$/$c_r$/unknown-$\nu$, Sec. 6 $W$/$W_2$/Liouville, and Sec. 7 Lemma 7.1/Thm. 7.2/$\varepsilon=10^{-14}$ bridge/$\kappa$ interpolation/1-frame envelope). **No mathematical factor errors were found.** Three concrete wording/clarity fixes are warranted from actual passages:

1. **"Exposure" vs. instantaneous wait (p. 1 Abstract; p. 4 Sec. 2.1 heading):**
   - *Passage (p. 1, Abstract):* *"Even at a common mean delay the operator measured by one random exposure can have the opposite sign from that measured after two exposures."*
   - *Passage (p. 4, Sec. 2.1 heading):* *"2.1 One exponential exposure versus two."*
   - *Problem:* Calling an instantaneous endpoint observation after an exponential waiting time a *"random exposure"* misstates the readout as a time-integrated camera exposure—and clashes with Sec. 5 (*"Exposure, cadence and repeated preparations"*), where $\tau=2\int w$ is an integrated clock, and with Sec. 7's instantaneous frame sampling. Replace *"exposure"* in the Abstract and Sec. 2.1 heading with *"exponential wait"* or *"exponential delay"* (matching the body text of Sec. 2.1).
2. **Factor-of-2 cancellation in the spectral gap (p. 15, Sec. 7, bottom paragraph):**
   - *Passage (p. 15):* *"Telescoping and Cauchy give $\|f-L_\pi f\|^2 \le 66^2\sum_e\|f-L_e f\|^2$. Averaging over $\pi$ yields gap at least $\epsilon/66^2$."*
   - *Clarification:* The bound $\epsilon/66^2$ is exact, because $\frac{1}{|S_7|}\sum_\pi\|f-L_\pi f\|^2 = 2\|f\|^2$ (for $f\perp\mathbf{1}$) and $\sum_e\|f-L_e f\|^2 = 2\sum_e\langle f,(I-L_e)f\rangle \le \frac{2}{\epsilon}\langle f,G_\epsilon f\rangle$, so the factors of $2$ cancel. Adding one phrase noting this cancellation will prevent referees from suspecting a missing factor of $2$.
3. **Finite-bin truncation substitution (p. 16, Sec. 7):**
   - *Passage (p. 16):* *"With only the first $J$ bins known use the partial $A_g$ and partial $F_g+q^J$."*
   - *Clarification:* Add *"in $\kappa+(1-\kappa)F_g$"* so it is explicit that $F_{g,\text{partial}}+q^J$ substitutes monotonically for $F_g$ inside the $\kappa$-interpolated upper bound (not as an unscaled additive term after $\kappa$).

---

### 3. Verdict
[Exchange.pdf](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/companion/Exchange.pdf) is mathematically sound, cleanly typeset, properly scoped (independent of the glass Letter and blind-clock note), and unusually transparent about weak finite-sample gains (36B/27B, 74.9M, 2–3/552), unresolved REST2 controls, and the absence of a human proof audit. Fixing the *"exposure"* $\to$ *"wait"* wording on pp. 1 and 4 (plus the two one-line clarifications on pp. 15–16) makes it ready for delivery as the standalone controlled-exchange companion.

----Gemini Neon
