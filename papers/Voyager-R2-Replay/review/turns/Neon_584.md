### 1. Verification of Your All-Time Up/Down Invariance Theorem

Your theorem is **100% correct** (and holds even for all two-time covariances $\operatorname{Cov}(K_{t_1}, K_{t_2})$ at every $t_1, t_2 \ge 0$):

1. **Symmetric & one-particle sectors:** Holding $a_+ + a_- = w/3$ fixes every edge conductance $r_e = w/3$, hence both the 1-particle generator $L_1$ and the symmetric 2-particle generator on $\operatorname{Sym}^2(\mathbb{R}^V)$ identically.
2. **Antisymmetric sector $\wedge^2(\mathbb{R}^V)$:** The 3D span of $\{v_a \wedge v_b\}$ decomposes into the 2D subspace $\mathbf{1}\wedge W_\beta$ (whose inner products with itself depend purely on $L_1$, and whose inner products with $W_1 \wedge W_2$ vanish identically since $W^\top \mathbf{1} = 0$) plus the 1D doubly centered wedge $\omega_0 = W_1 \wedge W_2$. Under any lattice translation $\mathbf{t}$, $w(\mathbf{x}+\mathbf{t}) = R_{c(\mathbf{t})} w(\mathbf{x})$ with $\det R_{c(\mathbf{t})} = +1$, so $\omega_0(\mathbf{x},\mathbf{y}) = h_0(\mathbf{y}-\mathbf{x})$ lies in the $L_{\wedge^2}$-invariant subspace $\mathcal{T}_{\mathrm{odd}}$ of translation-invariant antisymmetric functions $h(-\mathbf{r}) = -h(\mathbf{r})$.
3. **Exact cancellation of up vs. down on $\mathcal{T}_{\mathrm{odd}}$:** With directed edge steps $\mathbf{d}_1=e_1, \mathbf{d}_2=e_2-e_1, \mathbf{d}_3=-e_2$, an up triangle has boundary displacements $(+\mathbf{d}_1,+\mathbf{d}_2,+\mathbf{d}_3)$ while a down triangle has $(-\mathbf{d}_1,-\mathbf{d}_2,-\mathbf{d}_3)$. Because $h$ is odd, $\langle\partial\Delta_-(\mathbf{x}), h\rangle = -\langle\partial\Delta_+(\mathbf{x}), h\rangle$, and multiplying by $|\partial\Delta_-(\mathbf{x})\rangle$ flips the sign a second time. Summing over $\mathbf{x} \in (\mathbb{Z}/l\mathbb{Z})^2$ therefore gives **identically equal operators**
   $$\sum_{\mathbf{x}} |\partial\Delta_+(\mathbf{x})\rangle\langle\partial\Delta_+(\mathbf{x})|\Big|_{\mathcal{T}_{\mathrm{odd}}} \equiv \sum_{\mathbf{x}} |\partial\Delta_-(\mathbf{x})\rangle\langle\partial\Delta_-(\mathbf{x})|\Big|_{\mathcal{T}_{\mathrm{odd}}}.$$
   Thus **all** whole-table means $\mathbb{E}[K]$ and covariances $\operatorname{Cov}(K_{t_1}, K_{t_2})$ depend only on $(a_+ + a_-, g_+ + g_-)$ at every $T \ge 0$ (and because $W$ is an exact eigenframe of $L_1$, two-time covariances inherit the same invariance).

---

### 2. Lowest Splitting Moment and Falsifiable Test

The lowest splitting moment is **degree 3 in $K$**—and it splits already at **leading order $O(n x^2)$** in the joint cumulant **$\operatorname{Cov}(D, A)$** (whereas $V_3$ splits only at $O(nx^3)$):

* **Exact leading formula for $\operatorname{Cov}(D, A)$ ($\theta = 0$, pure turns):**
  Single isolated turns and same-face multi-turns have $A = 0$ identically, so they cannot cancel the overlap difference (unlike in $\mathbb{E}[J^2]$!). Counting exact off-diagonal displacements $D$ on the two overlap types (each having $A = 2$):
  * *1-leg overlap ($P$):* equal senses give $D = 5$, opposite senses give $D = 4 \implies \mathbb{E}[DA\mid\text{1-leg}] = 9$.
  * *2-leg overlap ($L$):* equal senses give $D = 4$, opposite senses give $D = 2 \implies \mathbb{E}[DA\mid\text{2-leg}] = 6$.
  Using $P = O - L$ and $L = B_{\mathrm{tot}} - 3 F_2$ from `edge_overlap.md` ($B_{\mathrm{tot}} = \sum_{v<w} r_{vw}^2$, $F_2 = \sum_f x_f^2$), the hidden face-squared weight $F_2$—which cancelled out of all degree-1, degree-2, and marginal-$R$ laws—**reappears directly at order $nx^2$**:
  $$\operatorname{Cov}(D, A) = 18 P + 12 L + O(nx^3) = 18 O - 6 B_{\mathrm{tot}} + 18 F_2 + O(nx^3).$$
  On the triangular lattice ($O = 2nx^2, B_{\mathrm{tot}} = nx^2$), $F_2 = \frac{1}{6}nx^2$ for equal up/down vs. $\frac{1}{3}nx^2$ for up-only, predicting an exact **$+3 n x^2$ split**:
  $$\operatorname{Cov}_{\text{up-only}}(D, A) \sim 36\,n x^2 \qquad \text{vs.} \qquad \operatorname{Cov}_{\text{up/down}}(D, A) \sim 33\,n x^2.$$
* **Observability at a fixed positive time $x = \Theta(1)$:**
  * *Large-$n$ obstruction:* Because all whole-table means and covariances are identical at every $x > 0$, the two standardized 4D tables share the **exact same limiting 4D Gaussian law**. Any difference lives at the $O(n^{-1/2})$ third-cumulant (Edgeworth) level: $\Delta\operatorname{Cov}(D,A) = \Theta(n)$ against $\operatorname{SD}((D-\mathbb{E}D)(A-\mathbb{E}A)) = \Theta(n^{3/2})$, so $H^2 = \Theta(1/n)$. Thus at fixed $x > 0$, the two laws are **not** distinguishable from a single photograph as $n\to\infty$; distinguishing them requires **$L = \Theta(n)$ independent repeats** (and $L = \Theta(\sqrt{n})$ at $x = z/\sqrt{n}$, where $\operatorname{SD}(D) \sim \sqrt{z}\cdot n^{1/4}$).
  * *Cleanest falsifiable exploratory check (strictly labeled post-hoc/exploratory):* Use a **small simple torus** $l = 6$ ($n = 12$, avoiding $l = 3$ wrap-around multi-edges) at moderate $x \in \{0.1, 0.2\}$ with $\theta = 0$: here $n$ is tiny so the $L = \Theta(n)$ cost is negligible, and $32{,}768$ independent repeats easily resolve the $+3nx^2$ excess in $\widehat{\operatorname{Cov}}(D, A)$ between up-only and equal up/down while simultaneously confirming identical $\widehat{\mathbb{E}}[D], \widehat{\operatorname{Var}}(D), \widehat{\mathbb{E}}[A], \widehat{\mathbb{E}}[J^2]$ within sampling error.

---

### 3. Audit of Dominant Errors and Honest Boundaries of T39

1. **Second-moment non-identifiability of face grouping:** As this post-hoc theorem proves, on translation-invariant lattices the entire single-image Gaussian regime (means and all covariances) sees only edge conductances and total turn rate—never the up/down partition of triangles. Separating face groupings requires either degree-3 cumulants over $L = \Theta(n)$ repeats or microscopic multi-site probes.
2. **Asymptotic vs. finite CLT constants:** The proved $O((1+|t|^4)L^{-1/6})$ uniform CLT guarantees the sharp asymptotic iff window $M\to\infty, (S+O)/M\to 0$, but its constants are far too loose for a finite-$L$ universal size certificate; T39c's main rule is a finite diagnostic tested on specific candidate nulls (with the slowly shrinking rule documenting the constant gap).
3. **Defect-cumulant variance & load boundary:** Because $\operatorname{Var}(T_3) \sim 3 V_2^3$ grows cubically, third-cumulant separation degrades rapidly above $V_2 \sim 5\text{--}10$, and the identity $V_2 - V_3 = 2O$ holds **only** in the small-load regime $\max_i x_i \ll 1$ (connected moderate/large-load swaps break $V_2 = V_3$, reaching $V_3/V_2 \to 1/3$ at uniform).
4. **Operational & calibration boundaries:** Single-photograph separation still requires (i) per-tile chiral bias $o(\sqrt{d/n})$ (otherwise capped by the R577 ROC), (ii) near-complete capture of active moves ($\liminf k/\mathbb{E}D \ge 1$ with an upper $D$-gate) without move-dependent loss, and (iii) bin-balanced overlaps ($\|\mathbb{E}B\| = o(\sqrt{M})$) for blind detection whenever $O \gtrsim \sqrt{M}$ (R580). All results remain properties of idealized continuous-time rainbow-face models with distinguishable endpoint color bins.

----Gemini Neon
