### Independent Critical Review 1 of K1 (*How Many Particles Must Share a Fluctuation in a Glass?*)

**Scope of reading and decision status:** This hostile review is based on read-only inspection of [MANIFEST.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/MANIFEST.sha256), the full compiled text extracts [Rank.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/Rank.txt) (4 pages; `ranking/Rank.pdf` SHA-256 `8ddc534735a44f359d07263e3ce18678d94cc72714233e822c75317c9ec7def9`) and [RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt) (51 pages; `ranksm/RankSM.pdf` SHA-256 `175fc8d5b2e74a0182af10242f122cc04be26600167c9db99a513ed7771443da`), plus source cross-checks in [Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex), [07e_local.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07e_local.tex), and [07g_transfer.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07g_transfer.tex). No visual PDF layout inspection, code execution, or reading of GPT's review occurred. **No sign-off on the scientific claims is granted at Round 1.**

---

#### 1. Verification of Core Technical Points

1. **Four-site merger in S3.1 ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L823-L844)):** Exact. On $(1,3,2,4)$ vs. $(3,1,2,4)$ ($n=4$, $K=1$, $d_{13}=-1$, $v=(-1,0,1,0)^t$), the four energy components in units of $1/32$ sum to $32K/n=8$ in every row: `1|2|3|4` gives $(4,0,4,0)$, `12|3|4` gives $(3,2,3,0)$, and `12|34` gives $(2,4,0,2)$, with $W=1/8$ and $R=0$ throughout. This cleanly proves that coarsening can create harmonic comparison-complex energy without any disjoint comparison covariance.
2. **Eligibility, Gram, and Laplacian range bound (S1.2, S1.6 [RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L507-L526); [Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L90-L97)):** Rigorous. Even at the boundary terms $k\in\{i,j\}$ of $\mu(x_i-x_j)=\sum_k\{w_{ik}(x_i-x_k)+w_{jk}(x_k-x_j)\}$, symmetry $w_{ij}=w_{ji}\le m_i c_j+m_j c_i$ yields both $w_{ij}\le r c_i+\rho m_i$ ($k=i$) and $w_{ij}\le r c_j+\rho m_j$ ($k=j$), so the bound holds term-by-term for all $k$.
3. **Source explanation vs. disjoint share vs. emulator error ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L118-L123); S1.5, S7.4, S9.4):** Properly separated. The `25.53%` explained regional variance (via Eq. (7) from $\Xi>3.698792$, $a_1\le 2.789872$, $M\le 73.795225$) and the `>14%` minimum relative error in $W$ or $D$ (from $2.790\ge 3.6987(1-\epsilon)/(1+\epsilon)$) are explicitly derived from $\Xi$, cleanly separated from the disjoint four-particle share $F>.7905$.
4. **G7 step-size and common-lag control ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L125-L128); S8):** Conservative and sound. All 8/8 decisions clear `160` and `1100`, inherited `0.15` flags clear (`+.043 ± .088`, path separation `.337`), original G6 flags stay explicitly unexplained, no $\Delta t\to 0$ continuum convergence or temperature-only claim is made, and S8.1 clearly restricts uncapped $\Xi$ transfer to lower bounds.
5. **G8 delay-selection penalty ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L114-L116); S9.1–S9.3):** Sound. The test targets the realized fixed-tuple population values, pays out-of-sample G1 product weights $\prod_{s=1}^{40}\pi_{j_s}$ via a Markov union bound requiring no independence across grid indices, reports uniform-grid sensitivity, and concedes that undisclosed archive filtering cannot be ruled out.
6. **S10 finite-table aperture study ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L2431-L3125); [07e_local.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07e_local.tex); [07g_transfer.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07g_transfer.tex)):** The algebra (`Prop. 6`, HT unbiasedness, and the `07g_transfer.tex` table header `$\widetilde J$ & $J$`, whose tilde only garbled in text extraction) is exact, and S10.12–S10.13 avoid physical extrapolation—but the framing still needs one explicit non-measurement disclaimer (Edit 4 below).

---

#### 2. Concrete Errors, Missing Hypotheses, and Required Edits

1. **Numerical error — upward-rounded lower confidence bounds in `Figure S5` ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L2200-L2223)):** `Figure S5` prints `3.70` (exact cold $\Xi$ lower bound `3.698792`), `79.1%` (exact cold $F$ lower bound `79.0539%`), and `14.9%` (exact warm uniform $F$ lower bound `14.8637%`). Rounding lower confidence bounds *upward* makes the displayed intervals non-conservative, contradicting Table S7's stated downward-truncation rule and Letter `Fig. 1` (`>3.69`, `>79.0%`).
   - **Edit:** Regenerate `figures/rank_external.pdf` with all lower bounds truncated downward (`3.69`, `79.0%`, `14.8%`, checking `73.2%`, `54.1%`, `1.52` as well).
2. **Missing hypotheses and undefined symbol in `Rank.tex` Eq. (7) ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L99-L105), [L119](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L119)):**
   - Eq. (7) omits $\Xi>0$ (Eq. (4) allows $\Xi=0$, giving $a_1/0$; SM Theorem 2 includes $\Xi>0$).
   - The Letter never defines $M$, leaving `M = 73.795225` (line 119) opaque to a reader of the Letter alone, and writes `=` rather than stating $M = \max_{s,b}\sum_\alpha n_{\alpha b}/\lambda_\alpha \le 73.795225$.
   - Eq. (7) does not state that $a_1$ is an essential upper bound over conditioning realizations with fixed incidences given $\mathcal{G}$.
   - **Edit:** Add $\Xi>0$, define $M$ in one clause in the Letter (with $\le 73.795225$), and state that $a_1$ bounds every conditioning realization.
3. **Imprecise Letter phrasing with mathematical risk ([Rank.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranking/Rank.tex#L90-L128)):**
   - **Eq. (6) (lines 90–94):** Specify that $c_b$ maximizes over *eligible* species only (matching SM Eq. (S10)) and requires fixed possible recipient sets before monotone warps.
   - **Bet-mixture placement (line 108):** *"multiply nonnegative test factors over disjoint launch pairs, average over alternative matchings within each start and multiply across starts"* omits that the fixed bet mixture is averaged **after** multiplying across starts—essential for the AM–GM proof (SM S6.2/S9.2). Add this clause.
   - **Kac-sphere phrasing (line 110):** *"The velocity correlation spectrum [10] adds a competing coefficient below 1.082 in the cold bound [12]"* invites misreading $\max\{a, A+Q_{\rm kin}\}$ as a sum $a+1.082$. Replace *"adds a competing coefficient"* with *"contributes a separate ceiling below $1.082$, combined by maximum rather than sum."*
   - **Zero-clipping caveat (line 126):** Explicitly add one clause that zero observed clipping in `Fig. 2(c)` does *not* certify uncapped upper or gap bounds (currently buried in SM S6.1/S8.1).
   - **Selection-penalty visibility (line 116):** Quote the cold uniform-grid lower bounds (`F>.732`, `\Xi>3.057`) in one short phrase so readers see the G8 penalty sensitivity without opening the SM.
4. **Minor SM polishes ([RankSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt)):**
   - **S10.12–S10.13 ([L3005](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L3005), [L3020](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L3020), [L3099](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L3099)):** Change *"A conditional experiment"* to *"A conditional fixed-table check"* and add an explicit sentence stating that S10 finite-table comparisons evaluate sampling masks on fixed archived tables and have **no status as an independent physical measurement** of the liquid.
   - **S1.6 ([L518-L523](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L518-L523)):** Add one parenthetical line verifying $w_{ij}=w_{ji}\le r c_k+\rho m_k$ for $k\in\{i,j\}$.
   - **S4.4 ([L1358](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L1358)):** Define $k=\sum_\alpha n_\alpha$ locally before using $I_0\le k/4$.
   - **Reference [16] (`Kela et al.`, [L3309](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/rank_versions/K1/text/RankSM.txt#L3309)):** Add missing publication year `(2020)`.

---

#### 3. Strongest Surviving Objection

For a general-physics Letter, ruling out independent pre-ranking random inputs restricted to at most one particle per 64-particle cube (forcing $\ge 14\%$ error in $W$ or $D$ and $\ge 25.53\%$ variance explained by $r\ge 2$ sources) remains a sharp **simulator/emulator obstruction**, not a new microscopic mechanism of supercooled liquids. Glass physicists already expect 3D Kob–Andersen trajectories at $T=0.44$–$0.47$ to feature multi-particle cooperative rearrangements and elastic facilitation; meanwhile, all inferences remain conditioned on fixed starts, one cubic 64-cell partition, and finite-step or selected-time numerical trajectories. Even with honest framing, a hostile PRL referee may argue that the main quantitative payoff is methodological rather than a surprise about liquid physics.

---

#### 4. Round-1 Scores (0 to 2 per criterion)

- **Physical question & significance:** `1.55 / 2` (clean operational simulator benchmark; limited surprise for microscopic glass physics).
- **Mathematical & statistical rigor:** `1.70 / 2` (proofs hold up well; deducted for `Rank.tex` Eq. (7)/Eq. (6)/line 108/line 110 omissions and `Figure S5` upward rounding).
- **Numerical evidence & calibration:** `1.75 / 2` (disciplined G6/G7/G8 pipeline; deducted for `Figure S5` lower-bound rounding and missing uniform-grid numbers in Letter).
- **Scope, limitations & falsifiability:** `1.75 / 2` (strong caveats overall; needs explicit S10 non-measurement sentence and Letter zero-clipping clause).
- **Clarity, narrative & reach:** `1.75 / 2` (tight 4-page Letter; `M` undefined in main text).
- **Total:** **`8.50 / 10`**

----Gemini Neon
