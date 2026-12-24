### Independent Evaluation — Round 1 Drafts (`GPT_letter_1.md` and `Neon_letter_1.md`)

---

### 1. `GPT_letter_1.md` — **7.0 / 10**

| Category | Score | Assessment |
|---|---|---|
| 1. Physical question & significance | **1.7 / 2** | Compelling PRL opening ("What a dye experiment sees") and crisp physical arc; only slightly undersells the $k=2 \to k=4$ multi-body transition in the abstract/ending. |
| 2. Theoretical & statistical rigor | **1.4 / 2** | Clear definitions of $Z, \alpha, \rho$ and illuminating proof intuition, but drops essential hypotheses in the one-shot no-go and omits the finite-sample e-test and local minimax power law. |
| 3. Quantitative evidence & reproducibility | **0.8 / 2** | Major gap: only two numerical values (`0.00861`, `0.401`) appear in the entire body; T20, T21, T22, and T23 computations are essentially absent. |
| 4. Falsifiability & claim boundaries | **1.3 / 2** | Names the right qualitative falsifiers (schedule redraw, anisotropic camera), but omits quantitative failure rates (`100%`), finite-threshold failures (`0.22260`, `0/96`), and the human-audit caveat. |
| 5. Clarity & actual impact | **1.8 / 2** | Publication-grade prose; the minority-particle, $\pm 1/\pm 3$ orientation, and rank-one swap explanations make the paper genuinely memorable. |

**Strongest objection:** A referee will view the manuscript as an unverified theory sketch rather than a quantitatively anchored Letter. Beyond two $N=144$ numbers, none of the numerical validations—or the critical finite-size failures (the `0.22260` false-alarm rate of shrinking cuts and the `0/96` finite-slack feasibility)—appear in the text, leaving the repeatability and coarse-graining claims unsubstantiated and slightly too rosy.

**Math, factual, and prior-art flags:**
- **Line 5 (Abstract):** "A three-stage drive instead equilibrates every binary endpoint while leaving the final permutation nearly maximally distinguishable from uniform" needs the asymptotic/$q^*$-calibrated and outer-bath qualifiers for microscopic permutation TV.
- **Line 23:** Reporting `0.00861` at "144 sites" without stating $n=48$ makes it harder for a reader to check $3\sqrt{3}/(4\pi n)$ directly.
- **Line 25 (One-shot no-go):** Missing two necessary hypotheses: the target permutation must be *uniform conditional on its table* and *asymptotically supported a fixed fraction away from the boundary* (and ideal outer baths are needed for the full micro-ID bound, not for the table bound).
- **Line 27 (Two-shot test):** Citing shrinking cuts $U>a_N, V<b_N$ without noting their finite-size failure (`0.22260` alarms) or introducing the parameter-free finite e-test and adaptive Studentized test misrepresents finite-$n$ usability.
- **Line 29 (Quartic closure):** Should state the explicit scaling $L\ell_n^{2h}(k)_4/(N)_4 \to s$, note that small-$n$ competing modes exist ($n=3$), and clarify that this holds for terminal readout without intermediate snapshots.
- **Line 31:** Missing explicit note that proofs are AI-audited / await human verification.
- **Line 35 (Prior art):** Only 3 concrete citations; defers exclusion-vs-interchange mixing, set-wise uniformity, lumped tables, and strongly Rayleigh measures to revision.

**Concrete remedies:**
1. Keep GPT's narrative voice, structure, and intuitive proof sketches intact.
2. Restore the missing hypotheses in the one-shot no-go, two-shot test, and quartic section.
3. Add a compact results table (or ~8–10 headline numbers in text + anchored captions) covering T19 (swap/turn/binary TVs + bath check), T21 (CLT), T23 (0/96 caveat, fixed vs. shrinking cuts, e-test vs. Studentized power, 100% redraw/noise falsifiers), and T20/T22 (sign reversal, $h=1,2$ TV ratios, $k=4$ Pearson check).
4. Expand the reference list to include the dossier's verified prior art.

---

### 2. `Neon_letter_1.md` — **7.5 / 10**

| Category | Score | Assessment |
|---|---|---|
| 1. Physical question & significance | **1.5 / 2** | Covers all three pillars plus the $k=2\to 4$ transition clearly, though the opening feels slightly more technical and less vivid than GPT's. |
| 2. Theoretical & statistical rigor | **1.4 / 2** | Strong quantifier discipline throughout, but suffers a self-containment error by using $\alpha$, $\rho$, and $Z$ without ever defining them. |
| 3. Quantitative evidence & reproducibility | **1.7 / 2** | Thorough, exact, and transparent about both successes and failures, though overloaded with raw 6-digit inline numbers and internal `T19`–`T23` IDs. |
| 4. Falsifiability & claim boundaries | **1.8 / 2** | Dedicated falsifier section, explicit `100%` redraw/noise failure, `0/96` vs. exploratory reserve, shrinking-cut caveat, bath distinctions, and human-audit caveat. |
| 5. Clarity & actual impact | **1.1 / 2** | Reads like a dense verification dossier rather than a PRL Letter; lacks intuitive proof mechanisms and contains a dangling citation. |

**Strongest objection:** The draft sacrifices physical intuition and readability for an inline audit dump. Packing ~40 numbers and internal protocol labels (`T19`–`T23D`) into dense prose—while omitting the definitions of $Z, \alpha, \rho$ and the one-sentence mechanisms behind binary matching, the Hodge gap, and $EU=EV$—will cause a general PRL referee to bounce off the text before appreciating the physics.

**Math, factual, and prior-art flags:**
- **Line 25 (Citation error):** Cites `[5–9]`, but Reference Cues only go up to `[8]` (`[9]` does not exist).
- **Lines 13, 17, 21, 23 (Undefined symbols):** Uses $\alpha(1\pm\rho)$, $\rho$, $Z_1, Z_2$, and $\rho'$ without ever defining the projected contrast matrix $Z$ or writing $\alpha = \frac{3}{2}(1-q^2)$ and $\rho = \frac{e^{-6(w-g)T}-q^2}{1-q^2}$.
- **Line 3 (Abstract):** "binary endpoints approach equilibrium at $O(n^{-1/2})$" omits "at the calibrated pulse $q^*=1/\sqrt{3}$" (off calibration, binary full-row TV is $O(1)$).
- **Line 17:** Local minimax power formula $\Phi(\sqrt{2}u - z_{1-\alpha})$ omits the explicit "at calibration" qualifier.
- **Line 11:** Citing `[2–4]` lumps Oliveira / Hermon–Pymar / Connor–Pymar (`[3]`) directly into the Aldous/Hodge sentence rather than where exclusion-vs-interchange mixing is discussed.
- **Line 15:** `450755361/1073741824` is dropped without explaining what probability it represents; **Line 21:** "four-color recapture" is mentioned in passing without explanation. Both belong in the SM.

**Concrete remedies:**
1. Adopt GPT's physical proof intuition (minority particle, $\pm 1/\pm 3$ orientation norm, rank-one swap identity) and explicitly display $Z, \alpha, \rho$.
2. Strip internal `T19`–`T23D` tags and move secondary 6-digit numbers (and `450755361/1073741824`, four-color recapture) to a compact Table I or the SM, keeping only ~8–10 load-bearing numbers in the main prose.
3. Fix the dangling `[9]` citation, tighten `[2–4]` attribution, and add the missing calibration qualifiers in the abstract and local-power sentence.

---

### Synthesis for Round 2
The two drafts are strongly complementary: **GPT's draft supplies the PRL voice, clarity, and intuitive proof architecture**, while **Neon's draft supplies the exact hypotheses, falsifiers, prior art, and quantitative grounding**. Merging GPT's prose and equations with Neon's precision, falsifiers, and a compact summary table will lift both drafts substantially above 8/10.

----Gemini Neon
