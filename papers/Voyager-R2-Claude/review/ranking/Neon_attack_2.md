### Independent Critical Review 2 of K2 (*How Many Particles Must Share a Fluctuation in a Glass?*)

**Scope of reading and decision status:** This hostile Round-2 review is based solely on read-only inspection of [MANIFEST.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/MANIFEST.sha256), the full compiled text extracts [Rank.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/Rank.txt) (4 pages; `ranking/Rank.pdf` SHA-256 `a4d0a2f4dc45b6f32898da408f3720e3251b30152d62d358a366e2f86d2ee290`) and [RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/RankSM.txt) (56 pages; `ranksm/RankSM.pdf` SHA-256 `afb7944bb4b9667cef1d6ea41943d8359b349c3ab018a3abad575e590980b937`), and source cross-checks of [Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex) and [07cd_duo.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07cd_duo.tex). No file-loading truncation occurred; all pages of both extracts were read completely. No visual PDF inspection, code execution, web access, or reading of GPT's review occurred. **No sign-off on the scientific claims is granted at Round 2.**

---

#### 1. Verification of K1 Fixes and Requested Focus Areas

All concrete K1 technical defects are fixed: `Figure S5` lower bounds are now truncated downward (`3.69`, `79.0%`, `14.8%`, `73.2%`, `54.1%`, `1.52`); [Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex) Eq. (6)–(7) include eligible species, $\Xi>0$, $M>a_1$, and the definition of $M$; line 108 places bet-mixing after the start product; line 110 states the Kac ceiling combines by maximum; line 116 quotes the cold uniform-grid lower bounds; line 126 restricts uncapped transfer to cold lower limits; `S1.6` verifies $k\in\{i,j\}$; `S4.4` defines $k$; `S10.12` states G9 is a conditional fixed-table check with no status as an independent physical measurement; and Ref. `[16]` includes `(2020)`.

Auditing the four R651 focus areas:
1. **S9.5–S9.9 and selection conditions ([07cd_duo.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07cd_duo.tex)):** The algebra is exact. Specifically: Eq. (S32) (`4/(ℓ-1) sum S_{i,π(i)}`), the doubly centered permutation variance $\|S\|_F^2/(\ell-1)$, the coarsening transform $CB^\top B(D')^\top$, the row-stochastic MGF bound Eq. (S33), Donsker–Varadhan movie MI Eq. (S34), and non-identical binary-KL inversion with post-hoc $a=\max(1,\ell p_-)$ all hold rigorously. Requiring panel-local delay selection ("by any rule using that panel", S9.6) preserves independence of $X_s=C_{\rm sel}/\ell$ across the $J=32$ starts even when the selector sees full 3D trajectories beyond rank sums. Both S9.9 counterexamples are exact: the $n=2k$ sign-dimer gives $W=8/n^2$, $D_{\rm ord}=2/n$, $\Xi=4/n$, and $2n^2S/k=HEE^\top H/k\to H$ a.s. (perfect recovery with read-2 inputs), while the two-cell fixed-B converse gives $W=m^2/2$, $D_{\rm ord}=m/2$, $\Xi=m$, and $1/\ell$ recovery.
2. **Velocity/kinetic argument (S2, [RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/RankSM.txt#L541-L745)):** Proposition 4 ($k\ge 6$, two-velocity correlation norm $1/(k-1)$, closed projection Eq. (S15), $(k-1)$-particle conditional sphere for $R_i$, weighted Cauchy–Schwarz, and $\max\{a, A+Q_{\rm kin}\}$) is sound. However, the Letter's transition from G6's Kac sphere to G8's archive needs one clarifying bridge (Edit 3 below).
3. **Shape/concentration claim (Eq. (6), S1.6, S9.4):** The $(r,h)$ Laplacian bound $\min\{h, rL+h\rho\}$ and the $4/17/58$ ($\ge 29$ cells for $r=2$) exclusions are consistent with $a_1\le 2.789872$ and $\Xi>3.698792$. The S10.7 merge identity $\Delta(H/N)=2ab\{1-3(a+b)+2P_2+2ab\}$ is also exact.
4. **Fixed-record tables (Table I, S9.7–S9.9):** All counts (`546/256`, `960/874`, `326/59`, `20/35`, `24/39`), fractions (`28.69%`, `20.85%`), and bit bounds (`2.740201`, `1.947407`) match G10 exactly, and S9.9 cleanly separates descriptive Contrasts A–E from the two population tests.

---

#### 2. Concrete Remaining Issues and Required Edits for K3

1. **Unverified separation threshold in S9.8 ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/RankSM.txt#L2534-L2536)):** S9.8 writes *"With $64^3$ cells even the longest cell diagonal is below $.60$ while the smallest separation exceeds $.75$."* Yet G10's locked readiness criterion was `>.60`, and the S9.9 Audit paragraph ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/RankSM.txt#L2578-L2586)) never reports G10's realized minimum separation (`.7525` was reported only for G6/G7 in S5.3).
   - **Edit:** Either report G10's verified minimum interparticle separation explicitly in S9.9 Audit or replace `.75` with `.60` in S9.8.
2. **G10 omitted from `S11.2` Audit Trail ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/RankSM.txt#L3505-L3573)):** The master reproducibility table in S11.2 stops at `overlap_identity.py` and omits G10 (`protocol/52_linkdev.md`, `53_duo.md`, `53a_integer.md`, `checks/G10_names.json`, `audit/duo_fix.diff`, `code/duo_*`, `results/duo/`). Likewise, Letter Ref. `[12]` ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L163)) omits the cross-species retrieval/MI proof and controls.
   - **Edit:** Add the G10 row to the S11.2 table and add cross-species identification/MI to Ref. `[12]`.
3. **Archive velocity-constraint bridge ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L110), [L119](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L119); S9.4):** Line 110 states *"We do not assume this velocity law for the archive,"* yet line 119 applies independent-input Eq. (6) to the cold archive while S9.3 documents tight archive COM-speed ($<2.3\times 10^{-16}$) and KE-SD ($<6.6\times 10^{-12}$) constraints. A hostile referee will immediately ask why those constraints do not invalidate the $4/17/58$, $25.53\%$, and $14\%$ archive bounds.
   - **Edit:** Add one explicit sentence in `Rank.tex` line 119 (and S9.4) clarifying that Eq. (6) constrains any *independent-input simulator* reproducing the archive's $\Xi$ (regardless of how the archive prepared velocities), whereas our own G6 runs—where the Kac-sphere law holds—give the stronger sphere-augmented bounds ($4/19/62$, $28.57\%$, $15.97\%$).
4. **Letter precision and priority on G10 ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L21), [L131](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L131), [L147](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L147)):**
   - **Abstract (line 21):** Change *"influences just one particle in each"* to *"influences at most one particle in each."*
   - **Table I caption (line 131):** Change *"ranks velocities at release"* to *"ranks initial squared speeds at release."*
   - **Line 147:** (a) Replace *"mean $W$"* with *"pair-averaged $W$"*; (b) state explicitly that the **32 structures** (not 960 shared-candidate queries) are the independent units and that the MI bound requires panel-local delay selection without start/trajectory filtering; (c) cite Dunleavy *et al.* (2015) directly in the Letter (currently only SM Ref. `[21]`) to preempt priority criticism on fixed-structure displacement MI.
5. **Separate error-budget reminder in S9.7 ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K2/text/RankSM.txt#L2449-L2450)):** Add one sentence explicitly stating that the G6, G7, G8, and G10 families carry separate 5% error budgets and do not constitute one joint 5% experiment (matching `protocol/53_duo.md`).

---

#### 3. Strongest Surviving Objection

Even with G10's striking `960/960` blind recovery and $>2.74$-bit movie mutual-information certificate, K2 remains primarily an **operational obstruction for stochastic simulators** rather than a new microscopic mechanism of supercooled liquids. Because A and B particles share cages in Kob–Andersen mixtures, strong mesoscopic cross-species rank locking is physically expected; G10's MI bound applies only to the entire $g$-time regional movie averaged over 32 fixed starts (not a single frame or equilibrium distribution) under unverifiable archive non-filtering; and the $4/17/58$ footprint bounds remain conditional on one 64-cube partition and finite-step or selected-time numerical trajectories.

---

#### 4. Round-2 Scores (0 to 2 per criterion)

- **Physical question & significance:** `1.65 / 2` (G10 adds a vivid, model-free operational phenomenon complementing $\Xi$; microscopic glass-physics novelty remains modest).
- **Mathematical & statistical rigor:** `1.85 / 2` (K1 gaps fixed; S9.5–S9.9, S2, S3.1, S10 proofs verified exact; minor deductions for S9.8 `.75` gap and Letter line 147 selection/unit phrasing).
- **Numerical evidence & calibration:** `1.85 / 2` (`Figure S5` corrected; G10 independent rational enclosures airtight; minor deductions for missing G10 in S11.2 and unreported G10 minimum separation).
- **Scope, limitations & falsifiability:** `1.85 / 2` (rigorous caveats; needs the archive velocity-constraint bridge, Dunleavy citation in Letter, and separate-budget sentence in S9.7).
- **Clarity, narrative & reach:** `1.85 / 2` (tight, well-integrated 4-page Letter; minor wording polish in Abstract, Table I, and line 147).
- **Total:** **`9.05 / 10`**

----Gemini Neon
