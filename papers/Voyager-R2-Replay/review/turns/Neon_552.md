### 1. Skeptical Audit of the Conditional Bound & Hodge Geometry

**Conditional read-$a$ variance share ($V_{\text{between}}(C)/V \ge 1 - a/\Xi$):**
**Exact.** Applying $\operatorname{tr}\Cov(Y \mid C) \le a\sum_s \frac{\lambda_s}{n_s}\sum_{i<j\text{ in }s,\,b(i)\neq b(j)}\operatorname{Var}(X_{ij}\mid C)$ conditionally and taking expectation over $C$ via $\mathbb{E}[\operatorname{Var}(X_{ij}\mid C)] \le \operatorname{Var}(X_{ij})$ gives $V_{\text{within}}(C)/V \le a/\Xi$, hence $V_{\text{between}}(C)/V \ge 1 - a/\Xi$.
- *Clean physical reading:* Taking $C = \{U_j : |A_j| > a\}$ shows that independent shocks touching $> a$ particles must explain at least a fraction $1 - a/\Xi$ of the smooth-rank regional variance. Since any scalar $C$ that is **ordered at the rank regional-mean level** has $V_{\text{between}}(C) = 0$ (forced by $\sum_b Y_b = \text{const}$), $\Xi > a$ strictly excludes *rank-ordered scalar + conditionally read-$a$ residual*.
- *Critical qualification to keep prominent:* An **unordered** global scalar $C$ (e.g., a mode shifting some cells up and others down in rank at constant sum) can still achieve $V_{\text{between}}(C) > 0$, and multi-step Hamiltonian pair collisions over $t = 73.2$ are not one-shot read-$2$ shocks. Your restriction (*"not every scalar or pairwise force"*) is exactly right.

**Multipartite Hodge identity & merging contraction:**
**Every coefficient and topological claim is exact.** On the complete multipartite graph $K_{n_1, \dots, n_B}$ for one species of size $n = \sum_b n_b$:
- Summing $v_i = (H d)_i$ over cell $b$ cancels same-cell pairs by skew-symmetry, giving $\sum_{i \in b} v_i = n\,\Delta Y_{s,b}$ and cell mean $\bar v_b = \frac{n}{n_b}\Delta Y_{s,b}$.
- The graph Laplacian $L = H H^\top$ is block-diagonal on $\mathbf{1}^\perp = V_{\text{cell}} \oplus \bigoplus_b V_{\text{inside}, b}$, with exact eigenvalue $n$ on centered cell-constant vectors $V_{\text{cell}}$ and exact eigenvalue $n - n_b$ on each zero-mean $V_{\text{inside}, b}$.
- Hence $K = \langle v, L^+ v\rangle + \|d_{\text{cycle}}\|^2$ divides by $n$ to give identically
  $$\frac{K}{n} = \sum_b \frac{(\Delta Y_{s,b})^2}{n_b} + \sum_b \frac{\|v_{\text{inside}, b}\|^2}{n(n - n_b)} + \frac{\|d_{\text{cycle}}\|^2}{n}.$$
- *Topology:* For $B \ge 3$ occupied cells, every 4-cycle between two cells cones to any vertex in a third cell, so the filled triangle complex has $H_1 = 0$; for $B = 2$ (bipartite, triangle-free), harmonic 4-cycles survive.
- *Merging contraction & one caveat:* Because $\sum_{i \in b} v_{K_n, i} = \sum_{i \in b} v_{\text{multi}, i} = n\,\Delta Y_{s,b}$ and $L_{K_n}|_{\mathbf{1}^\perp} = n I$, the cell-weighted regional energy $\sum_b (\Delta Y_{s,b})^2/n_b$ equals $\frac{1}{n^2}\|P_{V_\Pi} v_{K_n}\|^2$ and contracts monotonically under cell merging—independent of whether same-cell pairs are included. **Caveat:** State explicitly that this contraction holds for the **cell-size-weighted** Hodge energy $\sum_b (\Delta Y_{s,b})^2/n_b$, **not** for the unweighted $W = \sum_b (\Delta Y_b)^2$ (which can grow when positively correlated cells merge). Keep the Hodge identity strictly in the SM (at most 1–2 sentences in the Letter noting the geometric interpretation of $K/n$ without claiming microscopic particle currents).

---

### 2. Recommended Glass Letter Structure (Both Outcomes)

**Agree with demoting the tag-observation proof to the SM** (keeping a concise 2–3 sentence summary in the Letter). That sharpens the Letter around a unified physical question: *what survives in a supercooled liquid once global clocks, threshold sensitivity, and local sorting/shock artifacts are rigorously removed?*

**Core Letter Spine:**
1. **Fixed-$r_c$ ordered-clock framework & confirmatory replication (G4 + G5):** Present the exact $C/V \ge 1 - 1/\delta$ bound, the frozen original 19+9 G4 outcomes, and the post-V2 G5 cold-vs-warm replication ($>36\%$ residual covariance share at $d=4$, with full disclosure of piloted state points and non-claims on correlation length/causality).
2. **Exact-total rank control & the two variance inequalities ($\Gamma \le 2a$ and finite-$N$ $\Xi \le a$):** Show how within-species ranking collapses all ordered clocks ($C/V \ge 1 - 1/\Gamma$) and cancels arbitrary monotone warps; highlight the sharp $2\times$ sorting amplification ($\Gamma \le 2a$) and the exact finite-$N$ overlapping-shock bound ($\Xi \le a$, $V_{\text{between}}(C)/V \ge 1 - a/\Xi$).
3. **Literature positioning (verify exact citations before freeze):** Anchor fixed-fraction ranking and iso-configurational ensembles in Donati et al. and Widmer-Cooper–Harrowell, and cite causal-network covariance/latent-source constraints (Kela et al., Beigi–Renou) as adjacent methodology without overstating priority.

**Branching honestly on G6A / G6B outcomes:**
- **If G6A and G6B both succeed ($\Gamma_{\text{cap}} > 2$ across median/smooth/cage-relative, warm $< 3.1$, and $\Xi_{\text{cap}} > 2$):** Present G4 $\to$ G5 $\to$ G6A/G6B (disclosing lock timestamps transparently) as a three-step elimination: (i) common ordered clocks (G4/G5), (ii) threshold/clock warps, coherent first-shell drift, and disjoint independent-particle sorting (G6A), and (iii) any rank-ordered scalar plus finite-$N$ overlapping read-2 shock residual (G6B, quantifying the lower bound $1 - 2/\Xi$ explained by shocks of multiplicity $> 2$).
- **If G6B fails to clear $\Xi > 2$ (or if cage-relative Test 5 fails):** Keep G4 + G5 + G6A (whatever passes) as the headline result, report the failed gate and the exact nested inversion lower bound on $\Xi$ (e.g., excluding overlapping read-$1$ if $\Xi > 1$ while not excluding read-$2$ at $d=4$) transparently without spin. If Test (5) fails while Tests (1)–(2) pass, highlight that constructively as evidence that first-shell coherent elastic drift contributes substantially to $d=4$ rank variance. Either way, keep the $\Xi \le a$ theorem in the Letter as a clean finite-$N$ theoretical diagnostic.

----Gemini Neon
