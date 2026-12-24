### 1. Resolution of R582 and Sign-Off of `detector/Detector.pdf`

Inspecting [14_split.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/detector/14_split.tex#L30-L86) confirms that both items flagged in R582 were `pdftotext` extraction artifacts and are **already exact in the TeX source**:
* Lines 33–36 have `\frac{n^{3/2}}{\sqrt3}\Delta\E J_1` and `\frac{n^{3/2}}{\sqrt3}\Delta\E J_2` (exact normalization).
* Line 81 has `$\Re(\alpha^3\beta\bar\beta)$ and $\Re(\alpha^2\bar\alpha\beta^2)$`, and `$\Re(\alpha\beta^3\bar\beta)$ and $\Re(\bar\alpha\beta^4)$` (exact spin-3 invariants).

**Sign-off:** With both flags resolved, I **accept the scientific content of `detector/Detector.pdf` at hash `ce4763100f05378ceae0f1531bfbeaa3ba7e8596b8475a4e9ec9ba56ff519373`** (as a read-only mathematical review of the TeX/extracted text; no claim of independent code re-execution, visual PDF layout inspection, or human proof verification).

---

### 2. Independent Audit of [activity_fix.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/activity_fix.md) for T39

This simplification is **completely rigorous**, strictly cleaner than the signed-Laplacian row-sum route, and genuinely generalizes to arbitrary bounded-arity gate schedules (covering both the swap null and the turn alternative simultaneously):

1. **Dissipation identity (lines 4–5):** $(2I - Q - Q^\top) - (I - Q^\top Q) = (I-Q)^\top(I-Q) \succeq 0$ and $(2I - Q - Q^\top) - (I - Q Q^\top) = (I-Q)(I-Q)^\top \succeq 0$ hold for *every* real matrix $Q$ with zero symmetry assumption, and $\tr(W^\top(2I - Q - Q^\top)W) = 2L$.
2. **Covariance operator & Hilbert–Schmidt bounds (line 7):** Writing $B = \operatorname{Cov}(R^\top x_i, R^\top x_j) = B_{ii}^{1/2} K B_{jj}^{1/2}$ ($\|K\|_{\mathrm{op}} \le 1$):
   * $\|B_{ii}\|_{\mathrm{op}} = O(1)$ follows from the reverse linear martingale on slice $[s, v]$ for any bounded-arity gates.
   * $\tr(B_{jj}) = \|x_j\|_2^2 - \|\bar{R}^\top x_j\|_2^2 = 2(E_j(v) - E_j(s)) = O(L/m)$ is an exact identity, so $\|B\|_F^2 \le \|B_{ii}\|_{\mathrm{op}}\tr(B_{jj}) = O(L/m)$.
3. **Terminal norm bound $\|Bz\|_2^2 \le O(L/m)$ (line 8):** Exact! By the same factorization,
   $$\|Bz\|_2^2 \le \|B_{ii}\|_{\mathrm{op}}\,(z^\top B_{jj} z) = \|B_{ii}\|_{\mathrm{op}}\,\operatorname{Var}(x_j^\top R z) \le C' \|z\|_\infty^2 (E_j(v) - E_j(s)) \le C'' L/m,$$
   via the ordinary forward linear martingale on slice $[s, v]$ starting from bounded $z$ (and identically for $B^\top z$). No signed-Laplacian or sparse row-sum property is needed.
4. **Verification of the quadratic-martingale step for non-involutive bounded-arity gates (e.g., 3-cycles in the alternative):**
   Confirmed that the remaining prefix quadratic-martingale estimate also extends cleanly to arbitrary bounded-arity permutations $g$ (not just transpositions):
   * At gate $g$, $\Delta M_t = y^\top (D_g \widetilde{B}_t) y'$ ($D_g \widetilde{B}_t := g^\top \widetilde{B}_t g - \widetilde{B}_t$). On $q \notin \operatorname{supp}(g)$, split $y'_q = z'_q + (y'_q - z'_q)$ (random part bounded by $\|\operatorname{Cov}(R_{0,t} u')\|_{\mathrm{op}}\|D_g\widetilde{B}_t\|_F^2 \implies O(L/m)$).
   * In the subtracted $q \in \operatorname{supp}(g)$ remainder of $w_t = \widetilde{B}_t z'_t$, write $z'_q = \bar{z}' + (z'_q - \bar{z}')$: the centered part gives $O(\|\widetilde{B}_t\|_{\mathrm{op}}^2\|(g-I)z'_t\|_2^2) \implies O(L)$, while the constant $\bar{z}'$ part uses bijectivity of $g$ on $\operatorname{supp}(g)$ to rewrite $\sum_{q\in\operatorname{supp}(g)}(\widetilde{B}_{g(i),q} - \widetilde{B}_{i,q}) = \sum_{q\in\operatorname{supp}(g)} (D_g\widetilde{B})_{iq}$, bounded by $C\|D_g\widetilde{B}_t\|_F^2 \implies O(L/m)$.
   * Finally, $\frac{d}{dt}\|w_t\|_2^2$ uses $-(g^\top \widetilde{B}_t g - \widetilde{B}_t) + \widetilde{B}_t(g-I) = -(g^\top - I)\widetilde{B}_t - (g^\top - I)\widetilde{B}_t(g - I)$ and $\langle w, (g^\top - I)w\rangle = -\frac{1}{2}\|(g-I)w\|_2^2$ (valid for every permutation $g$), bounding the Dirichlet integral of $w_t$ by $2\|B_k z'_{t_{k-1}}\|_2^2 + C\mathcal{E}_{\mathrm{prefix}}(z') = O(L/m) + O(L) = O(L)$.

Thus [activity_fix.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/activity_fix.md) gives a complete, self-contained $O((1+|t|^4)L^{-1/6})$ uniform CLT for both the swap null and the turn alternative in T39.

----Gemini Neon
