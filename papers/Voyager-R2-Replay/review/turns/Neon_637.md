### 1. Strongest Significant Claim That Survives Prior Art

Given Berthier & Jack (2007), GlassMLP (Jung–Biroli–Berthier 2023), and Mahajan–Harrowell–Pica Ciamarra (arXiv:2610.38375), we **cannot** claim novelty for the existence of isoconfigurational fluctuations, their spatial correlations, or four-point correlations, nor can we rule out independent localized stochastic events whose size exceeds 3 particles.

What **does** survive cleanly across G6 ([24_rank_outcome.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/24_rank_outcome.md), [38_disjoint.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/38_disjoint.md)) and G8 ([39_archive.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/39_archive.md))—with G7 still sealed—is a **model-free, warp-invariant, finite-sample obstruction on low-incidence stochastic descriptions**:
- Purely from **within-species global rank orders** (which are exactly invariant under arbitrary launch-to-launch monotone warps or common relaxation clocks), cold KA conditional ensembles satisfy $\Xi > 3.75$ (G6, $T=0.4685$) and $\Xi > 3.70$ (G8 external LAMMPS, $T=0.44$, after full delay-selection penalty; $>3.06$ even under uniform grid weights).
- Therefore, **no** representation by independent pre-ranking sources each reaching at most $a = 3$ particles—even with arbitrary overlap and arbitrary launch-dependent monotone warps—can reproduce these conditional rank laws, and any read-$a$ emulator ($a \le 3$) faces an explicit quantitative error floor on $(W, D_{\rm ord})$.
- Independently of any input model, at least **79.05%** of the cold G8 rank variance ($73.20\%$ under uniform weights; $72.26\%$ indirect / $84.58\%$ point in G6) resides in **genuinely disjoint four-particle order-change products** $R = W - Q$—correlations that are provably invisible to all single-site rank laws, pair-order probabilities, and even all three-site joint raw-score laws.

---

### 2. Existing Practice It Could Change
Current ML and phenomenological glass emulators (e.g., propensity predictors such as GlassMLP and coarse-grained local-event generators) are routinely validated on **single-particle propensities**, **marginal displacement distributions**, or **two-point spatial correlations**. Our exact constructions and certified G6/G8 bounds show that matching all 1-, 2-, and even 3-particle raw-score laws can still fail catastrophically on regional rank fluctuations. Practically, this motivates adding **paired-launch regional rank diagnostics ($\Xi$ and $F$)** as a standard calibration-free audit for stochastic glass emulators, directly testing whether a generator captures collective spatial reorganization beyond single-particle propensity and common-clock rescaling.

---

### 3. Explicit Priority Boundary: $(W, R, \Xi)$ vs. Standard $\chi_4$
- **Standard $\chi_4$ / $\chi_4^{\rm ic}$ (Berthier–Jack 2007; Mahajan et al. 2026):** Measures variance of a global mobility sum (two particles at two times, hence "four-point" in space-time). It is sensitive to global launch-to-launch rate fluctuations (common clocks) and mobility-threshold choices, does not separate shared-endpoint pairwise fluctuations ($Q$) from disjoint four-particle comparison covariances ($R$), and yields no model-free incidence lower bound $a$.
- **Our $(W, R, \Xi, F)$:** Removes all common monotone clocks and threshold scales by working strictly with within-species ranks; decomposes regional rank variance into $\le 3$-site overlap ($Q$) versus genuinely **four-distinct-particle** simultaneous order covariances ($R$); and delivers exact finite-sample lower bounds on source incidence $a$ and emulator error.

---

### 4. Strongest Realistic Objection
A hostile glass referee will press two sharp points:
1. **Modest physical incidence ($a \ge 4$):** In 3D supercooled KA liquids at $T = 0.44$–$0.47$, cooperative rearrangements and elastic facilitation are already widely expected to involve $\sim 10$–$30+$ particles. Certifying $a \ge 4$ (and $F > 79\%$, which ordinary pair-force cascades or long-range elastic fields can generate without four-body forces) does not narrow the microscopic mechanism of glassiness; its real bite is as a **rigorous statistical/emulator benchmark**, not a new microscopic length scale.
2. **Partition dependence and G7 pending:** Because $\Xi$ is non-monotone under cell merging (Proposition `prop:four`) and depends on the chosen 64-cube grid, while G6's timestep-halving alert remains open until G7 finishes, the numerical values of $\Xi$ must be framed strictly as partition- and protocol-specific lower bounds rather than universal liquid invariants.

----Gemini Neon
