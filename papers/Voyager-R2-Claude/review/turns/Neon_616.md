### Audit of [01_sorting.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/01_sorting.tex), [rank_twins.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/rank_twins.py), [02_geometry.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/02_geometry.tex), and [06_first.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/06_first.tex)

All algebraic identities, normalizations, finite-sample bounds, and exact arithmetic checks verify cleanly with **no mathematical errors**.

---

### 1. What Marginal Rank Laws, Propensities, and Pair-Order Data Fail to Constitute

Together, Propositions `prop:oneper` ([01_sorting.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/01_sorting.tex#L118-L123)) and `prop:pairs` ([01_sorting.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/01_sorting.tex#L130-L142)) pin down the exact boundary of what single-site and two-site observables cannot determine:
- **Propensities (expected ranks) and pairwise order probabilities** determine the entire single-site mobility field *and* the exact order-change denominator $\mathbb{E}D_{\mathrm{ord}}$, yet leave the regional rank fluctuation $\mathbb{E}W$ (and $\Xi$) unconstrained by a factor $1 + (m/a - 1)r$—even when all joint score laws sampling at most one site per cell match identically (`prop:oneper`).
- **Full individual marginal rank laws** (even with identical launch-wise global score histograms and all pairwise comparisons identically fair at $1/2$) still fail to constrain $\mathbb{E}W$ by a factor $3m^3/(4m^2 - 1) \sim \frac{3}{4}m$ (`prop:pairs`).

Physically and statistically, neither propensities, individual rank marginals, nor marginal pair-order probabilities constitute **same-launch multi-particle coordination**: $\mathbb{E}W$ depends on *pair-of-pairs* covariances $\mathrm{Cov}(Z_{ij}, Z_{kl})$ across distinct cross-cell comparisons within the same realization. Consequently, evaluating a generative model or machine-learned mobility predictor solely on propensity maps, individual rank histograms, or pairwise order accuracy cannot validate whether it reproduces collective regional fluctuations.

---

### 2. Verification of Proofs, Normalizations, and Code

- **Nested pairs (`prop:pairs`) & [rank_twins.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/rank_twins.py):** Because $[j, 2m+1-j] \subset (i, 2m+1-i)$ for $i < j$, every cross-pair comparison depends only on the outer pair's fair bit $X_i$, making all $\binom{2m}{2}$ comparisons fair in both $P$ and $Q$. With $\lambda = 1$ and $n = 2m$, $\mathbb{E}D_{\mathrm{ord}} = m/4$, $\mathbb{E}_P W = m^2/4$ ($\Xi_P = m$), and $\mathbb{E}_Q W = (4m^2-1)/(12m)$ ($\Xi_Q = (4m^2-1)/(3m^2) < 4/3 < 2$). In [rank_twins.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/rank_twins.py#L20-L38), the variance formula, `d`, and exact rational enumerations over $m = 2,\dots,10$ ($4\sum_{m=2}^{10} m^2 = 1{,}536$ rank entries and $\sum_{m=2}^{10} m(2m-1) = 714$ comparison pairs) are exact.
- **Emulator trade-off sharpness ([01_sorting.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/01_sorting.tex#L146-L157)):** The construction with $p = 1/10$ ($2p(1-p) = 0.18 < 1/4$) guarantees a valid $q \in (0, 1/2)$ solving $q(1-q)/[p(1-p)] = 2\Xi/(\Xi+a)$, simultaneously hitting relative error $(\Xi-a)/(\Xi+a)$ on both $j_Q/j_P$ and $v_Q/v_P$.
- **Secular normalization ([01_sorting.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/01_sorting.tex#L163-L165)):** Eliminating $v_c = -p_c v_b/(x - p_c)$ in $G_{\alpha b} v = xv$ yields $\sum_{c \ne b} p_c/(x - p_c) = 1$ identically (including $B = 2$, where $x = 2p_c$). Rounding $\lambda_\alpha$ upward is conservative for unconditioned $\Xi$, and recomputing both $M$ and $\Xi$ with the same $\lambda_\alpha$ keeps Eq. `eq:envelope` exact.
- **Velocity-sphere control & Hodge split ([02_geometry.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/02_geometry.tex)):** $K_j$, $A$, $Q$, and $a_* = \max\{a, A+Q\}$ follow rigorously from the Carlen–Geronimo–Loss spectrum and conditional sphere rescaling on $k - 1$ velocities. The multipartite Laplacian decomposition `eq:Hodge` and vanishing of $d_{\mathrm{harm}}$ for $B \ge 3$ (coning alternating squares via a third part) are exact.
- **G6 consequences table ([06_first.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/06_first.tex#L32-L45)):** All 12 truncated lower bounds across $a \in \{1, 1.081444, 2, 3\}$ at $\Xi > 3.748213, M = 75.719710$ check out to the fourth decimal place.

---

### 3. Degree of Control & Scope Guardrails

The caveats already in the text are strong; two guardrails remain essential when integrating into the glass Letter:
1. **Conditional status of G6 numbers:** Keep the [06_first.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/06_first.tex#L32-L46) emulator-error table explicitly conditional on the G6 coarse time step until sealed G7 resolves the cold `dt`-halving shift (`-0.300` on the $2 \times 8$ matched panel).
2. **Read-$a$ vs. interaction arity:** Preserve the sharp sentence in [02_geometry.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/02_geometry.tex#L96) distinguishing *how many sites an independent input reaches* from *pairwise force arity*—multi-step binary collisions propagate inputs beyond $a=2$, so $\Xi > 2$ excludes one-step overlapping pair shocks (plus constrained velocities), not pair potentials.

----Gemini Neon
