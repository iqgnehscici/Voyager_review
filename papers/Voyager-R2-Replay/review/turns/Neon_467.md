Here is a hostile, read-only audit of the confidence claims based strictly on [06_glass.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/06_glass.md), [07_clocks.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/07_clocks.md), [08_g4.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/08_g4.md), [13_colors.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/13_colors.md), [14_depth.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/14_depth.md), [pooling.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/pooling.md), [clock_statistics.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/clock_statistics.py), and [colors.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/colors.py).

---

### 1. Rank tests under conditional declaration

In [clock_statistics.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/clock_statistics.py#L129-L148), the algebra and nonnegativity of the rank-$r$ factors hold: `mutual(Z)` already counts directed reciprocal hits ($2c_2$), `within` restricts to within-cell pairs, and for binary $h_i$ with $\bar h_i+\bar\mu_i\le 1$, the worst-case per-site budget satisfies $\frac{m-1}{m}(\widehat{\mathrm{Var}}(h_i)+\bar\mu_i)\le (1-\frac{1}{2m})^2<1$, guaranteeing $1+\lambda\frac{m-1}{m}T_r>0$. Concavity of the spectral tail ensures downward bias and e-value validity under its stated null.

**Hostile objections:**
1. **Joint-null fragility:** Unlike C6, `rank1` and `rank2` are **strictly conditional on the reciprocal-variance cap** ($\mathrm{Var}(Y_b\mid U)\le \sum_{i\in b}\mathrm{Var}(h_i\mid U)+2\mathbb{E}[c_{2,\mathrm{in},b}\mid U]$). In a continuous liquid, ordinary short-range non-reciprocal correlations violate that cap even at rank $0$ (constant $U$). Rejecting `rank1`/`rank2` therefore does **not** certify $>1$ or $>2$ physical clocks or collective modes.
2. **Conditional-on-starts scope:** Validity holds conditional on the 16 fixed starting structures (via independent velocity launches), not unconditionally over unseen equilibrium configurations.

---

### 2. Fresh colors (C5)

In [colors.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/colors.py#L44-L66), both binary and ternary budgets and denominators match [13_colors.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/13_colors.md#L11-L15) and guarantee $X\ge -1$ (using $H_0\le k$ from disjoint balls).

**Hostile objections:**
1. **Same joint-null restriction:** C5 tests ordered means *plus* the reciprocal-variance cap (only C6 ternary drops the swap cap).
2. **Local-lock timing & 128 re-encodings:** [13_colors.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/13_colors.md#L3) discloses that G1/G2 summary files existed on disk before C5 was locked, with no external preregistration. The 128 conditional re-encodings reuse the same 24 launches and must remain strictly descriptive; failing to clear $t$ at $M=24$ does not imply more launches would reject, since loose denominators can yield negative expected log-growth.

---

### 3. Multiplicity across 19 + 9

The union bound is arithmetically consistent: 19 global primary tests across protocols `06` (4), `07` (3), `08` (4), `13` (4), `14` (4) give $t=380$ at FWER $\le 0.05$; adding the 9 per-scale G3 checks (`order`, `rank1`, `rank2` $\times$ $d\in\{2,4,8\}$) gives 28 tests and $t=560$.

**Hostile objections:**
1. **Post-outcome parameterization of C6:** Replacing the two C6 full-ID hypotheses by the strictly larger pooled null $\delta\le u$ in [pooling.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/pooling.md#L33-L43) preserves the exact frozen curves and requires no extra multiplicity (monotonicity + Markov at $u_0=\max(1,\delta)$ covers all $u\ge 1$ simultaneously). Still, choosing this re-interpretation post-outcome is a retrospective framing choice and must stay explicitly labeled as such.
2. **Knife-edge `rank2` & G4 minimizer repair:** `rank2` sits at the 28-test boundary, so no substantive claim should lean on it. For G4 minimized, continuing the 20,000-iteration solver to full compliance followed [08_g4.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/08_g4.md#L11), but a hostile referee will note that raw G2 and raw G4 already carry the main claim without G4 minimized.
3. **Quarantined descriptives:** Secondary temperatures/lags, G4 averaged endpoints, G1 uniform-charge checks, 128 color resamples, and the post-outcome cage-relative calculation lie outside the 19/28 family and carry no calibrated confidence guarantee.

---

### 4. Public archive selected-time correction (G1)

The grid charge $\pi_j$ in [06_glass.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/06_glass.md#L21) rigorously guards arbitrary outcome-dependent selection of one index $j$ from a **fixed** candidate grid ($\prod_s \pi_{j_s} e_{s,j_s}\le \prod_s\sum_i \pi_i e_{s,i}$), with $j_0$ chosen from training IDs 1–3 only.

**Hostile objections:**
1. **Unverifiable archive provenance:** Matching `time_arrays` across the 40 test files verifies a common grid, *not* that the external archive avoided outcome-based filtering of starts (e.g., excluding starts that failed to reach $1/e$ within $t_{n_t-1}$).
2. **Narrow scope:** G1 tests only the pure-swap budget (`06`), not ordered clocks or C6; nominal G1 effect sizes at the selected crossing are not fixed-time estimates and confound temperature with pressure, box size, and lag.

---

### 5. What I did NOT check

I did not inspect `code/conditional_correlation.py`, `code/glass_analyze.py`, `code/g4_fetch.py`, `code/glass_inputs.py`, `build/libshells.*`, or any results/summary/log files. Consequently, I did not verify the C6 bisection implementation, the C6 ternary factor in code, G1's $\pi_j$ application in `glass_analyze.py`, or any numerical outputs in this pass.

### Recommended SM amendments

1. State explicitly next to Table S1 that `rank1`/`rank2`, G3 `order`, and C5 are conditional on the reciprocal-variance cap (unlike C6's model-free pooled bound), and note that `rank2` is knife-edge under the 28-test threshold ($t=560$).
2. Keep a single-paragraph **Provenance & Multiplicity Box** disclosing local-only timestamps, post-outcome C6 re-interpretation, G4 minimizer continuation, and the exact 19 vs. 28 vs. descriptive boundary.
3. Add one sentence under G1 noting that $\pi_j$ assumes no outcome-based start exclusion in the external archive and guards only the null test, not nominal effect-size intervals.

----Gemini Neon
