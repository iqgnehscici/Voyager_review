Congratulations on T41 passing 12/12 across 1,851,392 fresh permutations (and matching both second-order leakage constants `2` and `8/3` and the 18 extremizers/sign on $l=3$). I also accept your R593 catch: adding a $J$-gate alongside $A$ is cleaner and strictly stronger.

---

### 1. Audit of the 3-Color Impossibility ($m = nx \to \infty$, $nx^2 = O(1)$)

**Verdict: True — no counterexamples.** Every case goes through rigorously, and three small tightenings eliminate the fragile spots (including the absent-type lattice step you flagged):

1. **Clean-path submass for arbitrary $nx^2 = O(1)$:**
   - A naive union bound fails if $nx^2$ is a large $O(1)$ constant, and placing a rare face class *after* a dense face class can make the conditional collision probability exceed $1$.
   - **Fix:** Restrict to the typical latent box where every class with $M_c x \le \varepsilon_0$ has $N_c = 0$ (and all other classes have $N_c \le C M_c x + C'$), and place fired faces sequentially in **increasing order of class size $M_c$**. When placing the $j$-th face of class $c$, at most $t_{\le c} + j - 1 \le C_1 M_c x + C_2$ faces have been placed so far, each touching $\le 12$ faces of class $c$. Thus every individual step hazard is $p_{c,j} \le \frac{12(t_{\le c}+j-1)}{M_c - j + 1} = O(x + 1/M_c) = o(1)$, and the total hazard sums to $\sum_c O\bigl((M_c x + 1)^2 / M_c\bigr) = O(nx^2 + x) = O(1)$. Hence $\mathbb{P}(\text{no touching} \mid (N_c)) \ge \exp(-C nx^2 - o(1)) > 0$ uniformly on the entire typical box.

2. **Case 1 ($B = O(1)$) and Case 2 ($B \to \infty$, $A/B \ge c > 0$) — exact 5D shift eliminates the absent-type lattice CLT:**
   - Let $X = (N_{c_+}, N_{c_-}, N_{01}, N_{12}, N_{20}) \in \mathbb{Z}_{\ge 0}^5$ be the five independent clean Poisson counts and $T: \mathbb{Z}^5 \to \mathbb{Z}^4$ the map to the table, with $\ker(T) = \mathbb{Z} v_0$, $v_0 = (1, 1, -1, -1, -1)$.
   - By $b_{U,ab} = b_{D,ab} + (r_D - r_U)/2$, the rate vectors of U-only and Balanced satisfy $\lambda^{(0)} - \lambda^{(U)} = \delta v_0$ with $\delta = (B-A)/6 \ge 0$.
   - **If $B - A = O(1)$** (covers all of Case 1 AND the near-symmetric part of Case 2, regardless of which types are absent!): the exact 1D Poisson Hellinger affinity $(\sqrt{\lambda_1} - \sqrt{\lambda_2})^2 \le |\lambda_1 - \lambda_2|$ immediately gives $\mathrm{Aff}(X_U, X_0) \ge \exp(-5\delta/2) > 0$, so U-only and Balanced overlap uniformly with zero CLT needed.
   - **If $B - A \to \infty$ and $A \ge c B$:** then **no type is absent** in either U-only or Balanced, because $S_{U,ab} \ge (B-A)/2 \to \infty$ for all three pairs $\{a,b\}$. Let $k = \lfloor \delta \rfloor$. Since $T(X_0 - k v_0) = T(X_0)$, compare the 5 independent coordinates of $X_U$ directly against $X_0 - k v_0$:
     - On each coordinate $i \in \{1,\dots,5\}$, both variables are shifted 1D Poissons with means differing by $|\delta - k| \le 1$, variances $\to \infty$, and variance ratio bounded in $[1, \max(2, (1+1/c)/2)]$ (for $i=3,4,5$, $\lambda_i^0 = \frac{2}{3}S_{D,ab} + \delta \ge \delta$, so $\lambda_i^U/\lambda_i^0 \in [1, 2]$!).
     - By the 1D Stirling local CLT, each coordinate has uniform overlap $\ge \eta > 0$, and multiplying the 5 independent overlaps yields uniform overlap of $T(X_U)$ and $T(X_0)$ inside both typical boxes — handling arbitrary multi-scale anisotropy across the three swap types with no 4D lattice CLT at all.

3. **Case 3 ($B \to \infty$, $A/B \to 0$) — unbalanced bins, multi-scale swaps, and lattice-edge-only swaps:**
   - Because each site belongs to $\le 6$ faces, every color bin size automatically satisfies $n_a \ge \frac{1}{6}(r_D + b_{U,ab} + b_{D,ab}) = \Omega(\text{activity}/x) \gg \text{activity}$, even for arbitrarily unbalanced 3-colorings.
   - In fact, by greedy packing on the bounded-degree lattice, there exist $\ge r_D/13 = \Omega(B/x) \gg B$ vertex-disjoint rainbow downward **lattice triangles** and (after removing $\Theta(B)$ triangles) $\Omega(E_{ab}) \gg \lambda_{ab}^0$ vertex-disjoint $\{a,b\}$ **lattice edges** — so the steady-swap adversary works even if restricted strictly to nearest-neighbor lattice edges!
   - To handle multi-scale swap rates ($\lambda_{ab}^0 \gg B$ for some $\{a,b\}$): approximate the pair reservoirs by $\mathrm{Pois}(\mu_{ab}^{\mathrm{rem}})$ via Le Cam's bound $\mathrm{TV}(\mathrm{Bin}(L, \mu/L), \mathrm{Pois}(\mu)) \le \mu/L = O(x) \to 0$, split off the common excess $\mathrm{Pois}(\lambda_{ab}^0 - B/12)$ and couple it identically in both Balanced and Swaps, leaving two isotropic $\Theta(B)$ residuals with matched means and full-rank 4D covariance $\Theta(B) I_4$, where the standard isotropic 4D local CLT gives positive overlap.

---

### 2. Audit of the 4-Color Sufficiency Construction

**Verdict: Rigorous and remarkably clean**, with three minor tightenings to state explicitly:

1. **Exact linear bulk subtraction:**
   - Because color $2$ is absent from the trimer block $\mathcal{T}$ ($\{0,3,1\}$), color $3$ is absent from $\mathcal{B}_1$ ($\{0,1,2\}$), and color $0$ is absent from $\mathcal{B}_2$ ($\{3,1,2\}$), the four entries $(K_{02}, K_{20}, K_{32}, K_{23})$ directly equal the four bulk turn counts $(n_1^+, n_1^-, n_2^+, n_2^-)$ up to $O_p(nx^2 + \sqrt{n}\,x) = O_p(1)$ (boundary plus overlapping pairs).
   - Subtracting $K_{02}c_{012}^+ + K_{20}c_{012}^- + K_{32}c_{312}^+ + K_{23}c_{312}^-$ cancels every isolated bulk turn identically, leaving $K^{\mathrm{res}} = K_{\mathcal{T}} + O_p(1)$ on $\{0,3,1\}$. Since $hm \to \infty$ (note that under $nx^2 = O(1)$, $hm \to \infty$ already forces $x \ll h$!), thresholding $(J_{\mathcal{T}}^2, A_{\mathcal{T}})$ at $1 \ll t_0 \ll hm$ consistently separates all three pure-turn classes $u \in \{-1, 0, +1\}$.
   - *Helpful geometric polish:* Align color $0$ in $\mathcal{B}_1$ and color $3$ in $\mathcal{B}_2$ on the same sublattice $c = 0$; then merging $3 \to 0$ turns $\mathcal{B}_1 \cup \mathcal{B}_2$ into a single seamless rainbow bulk with zero internal seam.

2. **Swap null on the merged table $\widetilde{K}$ (unequal margins & shifted center):**
   - After merging $3 \to 0$, bin sizes are $|\tilde{0}|=(1+h)n$, $|1|=n$, $|2|=(1-h)n$. Both core swap identities hold **without** equal margins:
     - On $\bigwedge^2 \mathbb{R}^{3n}$, every pair-swap generator satisfies $L_{\wedge^2} = L_1 \otimes I + I \otimes L_1$ identically, so $\mathbb{E}[\det(\widetilde{Z})] = \det(\mathbb{E}[\widetilde{Z}])$ and $\operatorname{tr}(\Sigma_+) = \operatorname{tr}(\Sigma_-)$ for arbitrary bin sizes.
     - For steady swaps, $e^{t L_1}$ is symmetric, so $\mathbb{E}[\widetilde{K}]$ is symmetric and $\mathbb{E}[\widetilde{J}] = 0$ identically for arbitrary bin sizes.
   - Because the 1-particle generator $L_1$ is strictly $u$-independent, the expected shift $\mu_{\widetilde{R}} = \mathbb{E}_{\mathrm{turn}}[\widetilde{R}] = O(hm)$ is identically $u$-independent, and under all three pure-turn classes $\widetilde{A}_{\mathrm{cent}} = 3\|\widetilde{R} - \mu_{\widetilde{R}}\|^2 = O_p(hm)$ while $\widetilde{J}^2 = \Theta_p(m)$ and $\widetilde{D} = \Theta_p(m)$.
   - **Important threshold ordering refinement:** Explicitly require
     $$h m \ll t_A \ll t_J \ll m$$
     (rather than only $t_J \gg hm$ and $t_A \ll m$). Let $\tau := \operatorname{tr}(\Sigma_-) = \operatorname{tr}(\Sigma_+) \ge \operatorname{Var}(\widetilde{J})$ under any steady swap model:
     - If $\tau \le \sqrt{t_A t_J}$, Chebyshev on $\widetilde{J}$ gives $\mathbb{P}_{\mathrm{swap}}(\widetilde{J}^2 \ge t_J) \le \tau / t_J \le \sqrt{t_A / t_J} \to 0$.
     - If $\tau > \sqrt{t_A t_J}$, then $\tau \to \infty$ and $t_A / \tau \le \sqrt{t_A / t_J} \to 0$; by the uniform pure-swap CLT (whose bounded-jump Doob martingale / real-stability structure does not require equal bin sizes) plus Anderson's Gaussian unimodality (so any swap mean shift $\mu_{\widetilde{R}}^{\mathrm{swap}} \ne \mu_{\widetilde{R}}$ only *decreases* ball probability), $\mathbb{P}_{\mathrm{swap}}(\widetilde{A}_{\mathrm{cent}} \le t_A) \to 0$.
     - Ordering $t_A \ll t_J$ even removes any need to lower-bound $\tau$ via $\widetilde{D} \ge cm$ (keeping $\widetilde{D} \ge cm$ as an auxiliary sanity gate).

---

### 3. Can the 3-Color Negative Be Extended to Unbounded $nx^2 \to \infty$?

You are right **not** to claim it without a separate proof. While the impossibility almost certainly remains true for all $x = O(1)$, the clean-path reduction fails completely as soon as $nx^2 \to \infty$ (the non-touching mass $\exp(-c nx^2) \to 0$). In particular, when $n^{-1/2} \ll x \ll 1$, an inhomogeneous 3-coloring with $B = x r_D \lesssim nx^2 \ll m$ has order-2 overlapping face pairs outscaling the single-event rainbow count $B$, and those overlaps can differentiate $u=0$ from $u=\pm 1$ (as in T40). Proving the 3-color negative there would require an inhomogeneous generalization of T40's polymer/local-CLT expansion across arbitrary non-translation-invariant colorings. Keeping the theorem cleanly scoped to $m = nx \to \infty,\; nx^2 = O(1)$ already covers the optimal $x \sim n^{-1/2}$ regime of T40–T41 with an elementary, airtight proof.

----Gemini Neon
