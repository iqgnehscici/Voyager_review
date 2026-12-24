### Independent Critical Review 2 of Compiled Pair P2

**Checked files (read-only):** [MANIFEST.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/MANIFEST.sha256) and complete extracted PDF texts [Palette.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/Palette.txt) (4 pp.) and [PaletteSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/PaletteSM.txt) (36 pp.). No code was executed, no PDFs were visually inspected, and no scientific sign-off is given in this round.

All targeted edits requested after P1 were incorporated cleanly (S4.3 untranslated branch, S5.2 left-action preimage identity $\pi_t^{-1}(u) = \pi_{t-}^{-1}(\tau u)$, S9.2 optional-$D_f$ note, S9.3 reversed three-color proof, S10.2 $cx < 1$, S11 reset-noise scaling, S12.4 third term $p_{BC}g_A^2$, and the Letter's rate-restriction, noise-anchor, and family-error wording). Below is a fresh hostile audit of P2.

---

### 1. Fresh Stress-Test of the Seven Target Areas

1. **S7–S13 (CLT, sparse fourth color, reporting noise, blind rule, heat propagation, heat fronts):**
   - **S7–S8:** The moving-particle Carleson embedding, exact transposition constant $128 U_0^2 D_0^2 \sigma^2$, stopped-compensator characteristic function limit, and S8 aggregated root-rate extension $64 L^2 U_0^2 D_0^2(1+C_*)\sigma^2$ hold without gaps.
   - **S9–S10:** Buffer geometry, Skellam coupling $O(sx^2)$, general weighted triangle trades (S9.3), and both noise converses (S10.1–S10.2) hold; S10.3's calibrated reconstruction works cleanly with S6's enlarged $a_n$ even without exact column sums.
   - **S11–S12:** The $M \sim \min\{kx/3, \sqrt{m}, x^{-1/2}\}$ construction, $\hat{r}/r \to 1$ under $\mathbb{E}D_f = O(M)$, rejection of both $\mathbb{E}D_f \gg M$ and $\mathbb{E}D_f \ll M$ (including $L = 0$ when all transfers are internal to $\{0,3\}$), and the Blaschke/Harnack + Duhamel + spectral-Jensen chain in S12 yielding $a = [2/\log(1/v)]^{1/7}$ all withstand hostile scrutiny.
   - **S13 (T46):** Exact complement $H^2 + T^2 = \mathbf{1}_{\pi(0)\ne 0}$, dominated convergence on both the hypercube and binary tree (including the root-reflection geometric tail for the $1-t$ factor), uniformization convolution, and asymptotic limits ($1.426078$ and $1.381977$) all verify.

2. **Upper budgets $r_n$ and $\mathcal{V}$ (S5–S6):**
   - Both Chebyshev ($\mathbb{E}X_i \le 4$ outside $C_0$), scan-order conditioning ($\mathbb{E}[X_i \mathbf{1}_{E_i}] \le 7\Pr(E_i)$), exact identity $\sum_{e\ni i} p_e t(e) = \mathbb{E}[X_i \mathbf{1}_{E_i}]$, and $B_* \le 7\mathcal{V}/(1-e^{-1})$ (no missing factor of 2, since every $e \in \mathcal{L}$ has at least one endpoint outside $C_0$) hold. Even at $v_n = 0$ ($a_n = m^{-1}, f = m^{-1/2}$), $\ell\sqrt{f} = \Omega(m^{3/4}) \to \infty$ and matched swaps ($\mathcal{V} = O(1)$) stay far below $m\sqrt{a_n f} = m^{1/4}$.
   - *Minor exposition gap ([PaletteSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/PaletteSM.txt#L781-L785)):* The proof states that edges of $\mathcal{H}$ reaching outside $C_0$ form a matching because two adjacent ones give a noncore endpoint membership probability $\ge (1 - e^{-1})^2 > 1/8$. That is *true* even if the two edges share a core endpoint $c \in C_0$ (since both firing puts each noncore endpoint in a 3-site component), but adding four words (*"whether they meet inside or outside $C_0$"*) will prevent a hostile referee from thinking a heavy star centered in $C_0$ breaks the matching.

3. **Active-population premise in the converse (S4 & Letter):**
   - Theorem 1 specifies a deterministic per-realization cap of at most $k$ sites of color 3 (and S4 handles arbitrary general weights via $L_k$, the sum of the $k$ largest $\lambda_i$). Avoiding the $k$ fourth-color sites fixes row/column 3 deterministically so the full 4-color table is recovered from the merged table.
   - *Compressed Letter proof gap ([Palette.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/Palette.txt#L360-L363)):* Saying *"Retain disjoint draws avoiding all $k$ sites of the fourth color... This gives a common mass at least $\exp[-C_y(1 + nx^2 + kx)]$*" omits *why* avoiding $k$ arbitrary observer-chosen sites costs only $\exp(-O(kx))$—namely, under the homogeneous turn laws and island priors every site carries incident intensity $O(x)$, so no coloring can concentrate color 3 on low- or high-load sites to dodge the cost (while S4 generalizes this to $L_k$). Adding one short clause (*"each site carrying incident intensity $O(x)$"*) closes that credibility gap in the Letter.

4. **Local vs. global coding:**
   - Cleanly separated throughout: global rainbow $c$ rejects swaps but hides $u$ by reflection; global trimer $dt$ maximizes $|r_D - r_U|$ but fails against hot swap islands; `R` isolates local forbidden transfers $(X, Y)$ inside a 1-hop buffered patch while the merged global bulk rejects swaps; T44's `R` vs. `P` (scattered patches) and `C` (unbuffered boundary) diagnostics (`3441` vs. `3083` and `3270`) honestly show that scattering degrades bulk performance even while preserving local accuracy.

5. **All mean-matching claims:**
   - Binary/single-tracer equality $\mathbb{E}K = V^\mathsf{T}\exp(Q)V$ holds strictly across $\mathsf{U}, \mathsf{D}, \mathsf{B}$ and homogeneous swaps ($x/3$).
   - T45's dimer-vs-island packet equality (`1 - e^{-18}` per directed edge type) holds separately for `F` and `R` (periodic interiors, boundary strips skipped) and explicitly disclaims mean equality with rotations, equality of individual tag matrices, and any causal slope in $V$ (noting peak site load shifts $9 \to 12$).
   - T43's deterministic islands cleanly state $O(1 + me^{-18})$ discrepancy rather than exact mean equality. All mean-matching claims are accurate.

6. **Priority & scope:**
   - Precedents [1]–[3] in the Letter and [1]–[11] in the SM are appropriately framed as motivation/context with explicit non-clearance of exhaustive priority (S16.3), explicit synthetic-only disclosure, outward-rounded finite binomial bounds (consistent between Letter p. 3 and SM S15.3), and clean quarantine of post-hoc analyses (`rare_cross.py`, `stress_spill.py`).

7. **Credibility of the compressed Letter proof — ONE remaining bridge needed:**
   - Look at [Palette.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/Palette.txt#L379-L381): T45 suddenly evaluates rule `R` using `$|K_{20} - K_{02}| > .16\sqrt{m}$` and `$|D_0 - D_1| \le 3$` after merging, whereas page 2 introduced only $J$ and $A = 3\|\Delta\|^2$! Without a one-sentence bridge explaining that (i) $|K_{20} - K_{02}| = \sqrt{2/3}|J|$ by conservation, and (ii) on T45's $1/4$-area patch $D_2$ shifts while $D_0 - D_1$ remains centered and still constrains steady swaps via the one-direction variance bound in [4] (S11–S12), a hostile referee will question why dropping $D_2$ does not open a loophole for swaps.

---

### 2. Specific Edits Recommended for P3

1. **[Palette.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/Palette.txt#L379-L381) (Letter):** Add one sentence bridging T45's `$|K_{20} - K_{02}|$` and `$|D_0 - D_1|$` cuts to $J$ and to the one-direction steady-swap constraint of SM S11–S12 (explaining why $D_2$ is omitted on a finite-fraction patch).
2. **[Palette.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/Palette.txt#L360-L363) (Letter):** Add one brief phrase noting that every site has incident intensity $O(x)$ in the homogeneous turn laws and island priors (explaining the $\exp(-O(kx))$ cost of freezing all $k$ fourth-color sites).
3. **[PaletteSM.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/pal_versions/P2/text/PaletteSM.txt#L781-L785) (SM S5.2):** Clarify *"whether they meet inside or outside $C_0$"* in the heavy-matching sentence.

---

### 3. Strongest Surviving Objection

The strongest surviving objection is physical rather than mathematical: the model restricts the observer to a single destructive registered color table on a vacancy-free filled lattice under time-homogeneous Poisson pair swaps with known $(x, \ell)$, whereas real dense particle experiments (e.g., colloidal crystals [1]) already record site positions when tracking particles and feature vacancies, cages, correlated errors, and potentially non-steady pair dynamics. Secondarily, while the Letter now honestly labels $(d,e)$-blind existence as asymptotic and reports the `32.3%` failure of finite heuristic $\mathsf{W}$, the wide gulf between the $[\log(e+1/\hat{r})]^{-1/8}$ asymptotic theorem and practical finite calibration remains an open operational limitation.

---

### 4. Scorecard (Common Five 0–2 Criteria)

| Criterion | Score | Notes |
|---|---:|---|
| 1. Significance of the physics question | 1.75 | Sharp separation of local 3-state algebra from single-table global inference; idealized registered-table channel remains main physical limit. |
| 2. Theoretical & statistical reliability | 1.90 | All core proofs (S4–S14) survive fresh hostile audit with zero structural errors; minor clarity edits in Letter T45/S4 and SM S5.2. |
| 3. Numerical evidence & reproducibility | 1.85 | Clean prospective suites T41/T43–T46, exact `0.25129` certificate, consistent outward rounding, honest post-hoc and failure reporting. |
| 4. Falsifiability & limits | 1.90 | Disciplined full-class minimax scope, four-way boundary, causal-slope disclaimer, synthetic-only status, and concrete empirical test. |
| 5. Letter clarity & likely impact | 1.85 | Crisp 4-page PRL arc; bridging $|D_0 - D_1|$ in T45 and the $O(x)$ site-intensity note in S4 will make the compressed proof fully credible. |
| **Total** | **9.25 / 10** | Ready for P3 sign-off round once the three targeted edits are applied. |

----Gemini Neon
