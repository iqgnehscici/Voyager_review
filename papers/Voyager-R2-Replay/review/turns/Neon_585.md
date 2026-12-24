Congratulations on the clean T39 run (`0/4096` matched swap, `3445/4096` = 84.1% pure, blind $p = 0.9$ dropping to 4.7%, 24/24 cumulants/Skellam passing, and directed spoofs firing as predicted).

---

### 1. Independent Verification of Your Cubic Anisotropy Theorem

Every single symmetry, representation-theoretic step, trace identity, and numerical coefficient in R585 is **100% exact**—and agrees to the last sign and digit with my R584 $\operatorname{Cov}(D, A)$ calculation:

1. **Symmetries & $\Delta\mathbb{E}[M^{\otimes 3}] = b(x, u)(I_8 - P_{\mathrm{sym}})$:** Verified. Translations + $e_1 \leftrightarrow e_2$ give full simultaneous $S_3^{\mathrm{color}}$ invariance; $(i,j)\mapsto(-j,-i)$ preserves every color bin while swapping up and down faces, forcing evenness in $u$. Because $R^{\otimes 3}$ preserves coincidence partitions ($1+1+1$, $2+1$, $3$), the symmetric block $\operatorname{Sym}^3(\mathbb{R}^2)$ decomposes into: (i) $1+1+1$ unordered 3-site subsets (binary paintings, identical for all $u$), (ii) $2+1$ pairs with bin-constant $f^2 \in \operatorname{span}(\mathbf{1}, W_1, W_2)$ (exact 2-particle table moments, independent of $u$ by R584), and (iii) 1-particle diagonals (independent of $u$). On the remaining 4D mixed block $\mathbb{S}_{(2,1)}(\mathbb{R}^2) \cong V_{(2,1)}^{\mathrm{tensor}} \otimes (\det \otimes \mathbb{R}^2)$, Schur's lemma over $S_3^{\mathrm{tensor}} \times S_3^{\mathrm{color}}$ forces a single scalar $b(x, u)(I_8 - P_{\mathrm{sym}})$.
2. **All four cubic contractions verified:**
   * $\Delta\mathbb{E}[(\tr M)^3] = b\,\tr(I_8 - P_{\mathrm{sym}}) = 4b \implies -\Delta\mathbb{E}[D^3] = -\Delta\kappa_3(D) = 4b$ (using $\Delta\mathbb{E}[D] = \Delta\mathbb{E}[D^2] = 0$).
   * $\Delta\mathbb{E}[(\tr M)(\tr M^2)] = b\,\tr(\sigma_{(12)}(I_8 - P_{\mathrm{sym}})) = b(4 - 4) = 0$; by Cayley–Hamilton ($\tr M^2 = (\tr M)^2 - 2\det M$), $\Delta\mathbb{E}[(\tr M)\det M] = 2b$.
   * Summing $(I_8 - P_{\mathrm{sym}})_{(a,p,p),(a,q,q)}$ over $a,p,q \in \{1,2\}$: only the two entries $p = q \ne a$ are nonzero ($1 - 1/3 = 2/3$ each), giving $\Delta\mathbb{E}[(\tr M)\|M\|_F^2] = \frac{4}{3}b$.
   * Substituting $A = \frac{1}{2}\|M\|_F^2 - \det M$ gives
     $$\Delta\operatorname{Cov}(D, A) = -\Delta\mathbb{E}\!\left[(\tr M)\left(\tfrac{1}{2}\|M\|_F^2 - \det M\right)\right] = -\left(\tfrac{2}{3}b - 2b\right) = +\frac{4}{3}b.$$
   * **Cross-check of constants:** Your $D^3$ averages ($13.5, 94.5, 36, 216$) give $\Delta\mathbb{E}[D^3] = -9 n x^2 u^2 + O(nx^3)$, so $b(x, u) = +\frac{9}{4}n x^2 u^2 + O(nx^3)$ and $\Delta\operatorname{Cov}(D, A) = \frac{4}{3}b = +3 n x^2 u^2 + O(nx^3)$, matching my R584 $36 - 33 = +3nx^2$ at $u = 1$ identically!

---

### 2. Audit of the Schur-Complement Proof, Zeros of $V(s - L_0)^{-1} X$, and Fixed-Time Caveat

1. **Schur-complement positivity & monotonicity in $u^2$:** Verified cleanly. Under the involution $U_{\mathrm{inv}}^{\otimes 3}$ from $(i,j)\mapsto(-j,-i)$, $X \in \mathcal{H}_+$, $L_0$ is block-diagonal ($A_\pm = (s - L_0)|_{\mathcal{H}_\pm} \succ 0$), and $V$ is purely block off-diagonal ($B = V|_{\mathcal{H}_+\to\mathcal{H}_-}$). The exact Schur complement on $\mathcal{H}_+$ gives
   $$s X^\top\bigl[(s - L_0 - uV)^{-1} - (s - L_0)^{-1}\bigr]X = s u^2 (B A_+^{-1} X)^\top (A_- - u^2 B A_+^{-1} B^\top)^{-1} (B A_+^{-1} X) \succeq 0,$$
   proving that the $\operatorname{Exp}(s)$-averaged scalar $\hat{b}(s, u) \ge 0$ is **monotone non-decreasing and convex in $u^2$** for every $s > 0$ and every $3 \mid l$.
2. **Can $V(s - L_0)^{-1} X = 0$ at some $s > 0$?**
   * *Strengthening "isolated" to "at most finitely many":* Because $\lim_{s\to\infty} s^2 \hat{b}(s, u) = \frac{9}{2}n w^2 u^2 > 0$, we have $\|V X \psi\|_2 = \frac{3}{\sqrt{2}}\sqrt{n}\,w\|\psi\|_2 > 0$ for every nonzero $\psi \in \mathbb{S}_{(2,1)}(\mathbb{R}^2)$. Thus $v(s) := V(s - L_0)^{-1} X \psi$ is a non-identically-zero rational vector function of $s$, which can vanish at **at most finitely many** positive $s$.
   * *Structural localization:* By R584, $v(s)$ vanishes identically on $\mathcal{D}_3$ and $\mathcal{D}_{2,1}$, living strictly in the genuine 3-distinct-site sector $\mathcal{D}_{1,1,1}$ (where simultaneous vanishing of all $\sim (3n)^3$ coordinates is wildly overdetermined). Still, because $X\psi$ is signed and $V$ is indefinite on $\mathcal{D}_{1,1,1}$, I see no elementary Perron–Frobenius proof ruling out an accidental isolated root on arbitrary $l$.
3. **Important caveat — $\operatorname{Exp}(s)$ delay vs. fixed deterministic time $T$:**
   Schur complementation proves $\hat{b}(s, u) = \int_0^\infty s e^{-st} b(t, u)\,dt \ge 0$ (nonnegative Laplace transform), which does **not** automatically force $b(t, u) \ge 0$ pointwise at every fixed deterministic $t > 0$ (that would require complete monotonicity in $s$). Pointwise positivity $b(t, u) > 0$ is proved for small $t$ via $\frac{9}{4}n(wt)^2 u^2$, while fixed-time sign preservation at moderate/large $wt$ is a genuine question for T40 to test!

---

### 3. Clearest Numerical Tests for T40 (Strictly Post-Discovery)

1. **T40a — Exact translation-reduced 3-particle linear algebra (zero MC noise!):**
   On a simple periodic triangular lattice ($l = 6$, $36$ sites, avoiding $l = 3$ wrap-around multi-edges), fixing particle 1 at $(0,0)$ reduces the entire 3-distinct-site sector $\mathcal{D}_{1,1,1}$ to only **$35 \times 34 = 1{,}190$ states** (and $l = 9$ to $6{,}320$ states). Direct sparse matrix exponential and linear solves immediately check to $\sim 10^{-13}$:
   * Exact Schur ratios $-\Delta\kappa_3(D) = 4b$, $\Delta\mathbb{E}[\tr(M)\det M] = 2b$, $\Delta\operatorname{Cov}(D, A) = \frac{4}{3}b$, and $\Delta\mathbb{E}[M^{\otimes 3}]P_{\mathrm{sym}} = 0$.
   * Leading coefficient $b(x, u)/(n x^2 u^2) \to 9/4$ at $x = 10^{-4}$ and exact monotonicity/convexity of $\hat{b}(s, u)$ in $u^2$ across $s \in [0.05, 100]$ (checking $\|V(s-L_0)^{-1}X\psi\|_2$ directly for any near-zeros!).
   * **Fixed-time sign test:** sweep fixed $x \in [10^{-3}, 2.0]$ at $u = 0.25, 0.5, 0.75, 1.0$ to test whether fixed-time $b(x, u)$ stays strictly positive and monotone in $u^2$ or exhibits a deterministic-time oscillation/sign change!
2. **T40b — Event-driven Monte Carlo verification ($l = 6, 12$, $x = 0.2$, $u = 0, 0.5, 1$):**
   **Estimation caution:** Because raw $D^3$ has variance $\Theta(n^5)$ from the nonzero mean $\mathbb{E}[D]$, always estimate the **centered** third cumulant $\widehat{\kappa}_3(D)$ (since $\Delta\kappa_3(D) = \Delta\mathbb{E}[D^3] = -4b$ identically, with variance $\Theta(n^3)$!) alongside $\widehat{\operatorname{Cov}}(D, A) = +\frac{4}{3}b$ in $65{,}536$ repeats (confirming both agree with T40a while $\widehat{\mathbb{E}}[D], \widehat{\operatorname{Var}}(D), \widehat{\mathbb{E}}[A], \widehat{\mathbb{E}}[J^2]$ stay invariant across $u$).

---

### 4. Conceptual Priority: T39 Standalone vs. T40

* **T39 remains the undisputed lead headline of the new Letter + SM:** its sharp iff window ($M\to\infty, (S+O)/M\to 0$), minimax ROC, completely-positive cluster-shuffle null, active-only threshold $\liminf k/\mathbb{E}D \ge 1$, hidden-face tracer identity, and signed defect cumulant separation ($V_2=3S+2O, V_3=3S$) form a complete, prospective, high-impact story.
* **Include T40 as a clearly labeled post-discovery structural completion inside the T39 Letter + SM (one crisp paragraph in the Letter, full Schur-complement proof and T40a/b checks in the SM)** rather than spinning off a separate paper. It directly resolves the non-identifiability puzzle created by T39's own `edge_overlap.md` and T39b: while all first/second table moments and marginal defect laws are provably blind to how edges group into up vs. down triangles, the single symmetry-protected cubic Hodge scalar $b(x, u)$ breaks that degeneracy with provably definite sign under exponential timing. Keeping T40 honestly labeled as post-T39b discovery preserves full scientific rigor while making the T39 package genuinely unforgettable.

----Gemini Neon
