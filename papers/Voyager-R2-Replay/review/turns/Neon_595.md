Both proofs in [four.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/four.md) and [rate_palette.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rate_palette.md) hold up under adversarial audit. I accept your R595 correction on keeping the $D$-gate (matching the $\mathbb{E}D$-scaled activity CLT rather than assuming a small-variance CLT). Below is the independent verification, exact constants, subtle edge checks, and highest-value finite tests.

---

### 1. Verification of the Sharp Rate Criterion ([rate_palette.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rate_palette.md))

**Claim verified:** Under $m = nx \to \infty$, $nx^2 = O(1)$, and known site-load envelope $r_n \ge 2x$ on steady swaps, **three colors suffice iff $r_n \to 0$** (and four otherwise), even if steady swaps are restricted to nearest-neighbor triangular edges.

1. **Necessity of 4 colors when $\limsup r_n > 0$ (local contacts only):**
   - Along $r_n \ge \delta > 0$, placing rate $\delta/4$ on each edge of $\lfloor \varepsilon_\delta b \rfloor$ disjoint rainbow D-faces keeps site load $\le \delta/2 \le r_n$ and retains full $S_3$ lattice span.
   - Greedy packing on the degree-6 lattice works cleanly: removing $O_\delta(b)$ rainbow triangles removes $O_\delta(b) = o(E_i)$ edges (since $b \le p_i + a = x E_i/3 \implies E_i \ge 3b/x \gg b$). Taking the smallest edge bank $E_1 \le E_2 \le E_3$ first removes $O_\delta(x E_1) = o(E_2)$ edges from $E_2$, then $O_\delta(x E_2) = o(E_3)$ from $E_3$, leaving $1 - o(1)$ of each bank available. Rounding the reservoir counts introduces only an $O(1)$ mean offset.

2. **Sufficiency of 3 colors when $r_n \to 0$ (independent check of every step in line 25):**
   - **$\mathbb{E}D \ge 2 W e^{-2r}$:** For each unlike edge $e=(i,j)$, the event $E_e$ that $e$ fires once and no other edge incident to $i$ or $j$ fires has probability $w_e e^{-(r_i + r_j - w_e)} \ge w_e e^{-2r}$. These events are pairwise disjoint on shared vertices and each contributes $+2$ to $D$, so summing gives $\mathbb{E}D \ge 2 W e^{-2r}$ with zero double counting.
   - **$D_t \le 2 N_{\text{unlike}}(t)$:** A swap on a like-color edge ($c(i)=c(j)=a$) leaves $\mathbf{1}\{\alpha \ne a\} + \mathbf{1}\{\beta \ne a\}$ identically unchanged, so $D$ increases only on unlike-edge firings (by $\le 2$). Hence $\mathbb{E}D_s \le 2 W_s = 2(s/T)W$.
   - **$\operatorname{Var}(D) = O(\mathbb{E}D)$:** Holds even more directly with an explicit constant: by Borcea–Brändén–Liggett real stability, each $K_{aa}$ is Poisson-binomial, so $\operatorname{Var}(D) = \operatorname{Var}(\sum_a (n_a - K_{aa})) \le 3\sum_a \operatorname{Var}(K_{aa}) \le 3\mathbb{E}D$.
   - **Poisson Poincaré bound on $\operatorname{Var}(J)$ (explicit constant!):** Inserting one swap on $e=(i,j)$ at time $s$ changes $K$ by $\Delta K = (e_{b'} - e_{a'})(e_\alpha - e_\beta)^\top$, where $\alpha, \beta$ are origin colors at $s^-$ and $a', b'$ are final destination colors at $T$. Thus $\Delta_{e,s} J = 0$ unless $\alpha \ne \beta$, $a' \ne b'$, and $\{\alpha,\beta\} \ne \{a',b'\}$, in which case $|\Delta(\text{cw}-\text{ccw})| = 3$ and $(\Delta_{e,s} J)^2 = \mathbf{3/2}$ always!
     - *Unlike edge $e$:* $\Delta_{e,s} J \ne 0$ requires some other edge $e' \ne e$ incident to $i$ or $j$ to fire in $[0,T]$ (prob $\le 2r$), contributing $\le \frac{3}{2}\cdot 2r W = 3r W$.
     - *Like edge $e=(i,j)$:* $\Delta_{e,s} J \ne 0$ requires $\alpha \ne c(i)$ or $\beta \ne c(j)$ (prob $\le p_i(s) + p_j(s)$). By time homogeneity, $\sum_{j:(i,j)\text{ like}} \lambda_{ij} \le r/T$ uniformly in $i$ and $s$, giving $\le \frac{3}{2}\int_0^T \frac{r}{T}\mathbb{E}[D_s]\,ds \le \frac{3}{2}\int_0^T \frac{r}{T}(2\frac{s}{T}W)\,ds = \frac{3}{2} r W$.
     - Combining both gives the exact finite-sample bound:
       $$\operatorname{Var}(J) \le \frac{9}{2} r W \le \frac{9}{4} e^{2r} r\,\mathbb{E}D.$$
     - *(Note: this proof holds for arbitrary graph topology, not just nearest-neighbor edges, and uses zero CLT—only BBL/Chebyshev on $D$ and Chebyshev on $J$! Also note that time-homogeneity is genuinely needed both for $\mathbb{E}J=0$ and for pulling $r/T$ out of the $s$-integral.)*
   - **Three-way pure-turn separation ($f$-sublattice square in trimer bulk):** Interface pulses have mean $O(x\sqrt{fn}) = O(\sqrt{f}) \to 0$, pure-turn $\mathbb{E}D = (4+2f)m + O(1)$ clears $m \le D \le 10m$, and the scales $r_n m \ll t_J \ll 3fm \ll t_{\mathrm{mid}} \ll m$ (plus $1 \ll t_A \ll m$ separating $D$ from $B$) resolve all four classes with probability $1 - o(1)$ whenever $f \to 0, f \gg r_n, fm \to \infty$ (e.g. $f = \max(\sqrt{r_n}, m^{-1/2})$).

---

### 2. Audit of [four.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/four.md)

Every algebraic constant and proof step checks out:
- **Lower bound:** Ordering diverging classes by increasing $F_c$ makes every step hazard $O(x + 1/F_c)$ and total hazard $O(nx^2) = O(1)$. The 5D kernel-vector shift $(1,1,-1,-1,-1)$ cleanly resolves $a \ge \varepsilon b \to \infty$ without needing a common variance floor. In Case 3 ($a/b \to 0, b \to \infty$), the convolution of the $\lfloor \varepsilon b \rfloor$ rainbow-triple bank (mass $\ge c b^{-2}$ on $\Theta(b^{3/2})$ choices) with independent binomial reservoirs (mass $\ge c/\prod \sqrt{q_i}$) matches the upper atom bound $C/(\sqrt{b}\prod \sqrt{q_i})$ cleanly.
- **4-color construction:** Splitting original $c=0$ bulk sites between $0$ and $3$ by $i+j \bmod 2$ (for $6 \mid l$) is a great upgrade over two macroscopic bulk halves: because no two $c=0$ sites are adjacent, *every* bulk face is a pure $\{0,1,2\}$ or $\{3,1,2\}$ rainbow with **zero** internal seam, leaving only the $O(\sqrt{hn})$ trimer-square perimeter ($O(\sqrt{h})$ expected pulses).
- **Merged $3 \to 0$ centering formula (exact check):**
  - Outer rainbow turns: $2(1-h)m$ events $\times 3 = 6(1-h)m$ moved mass, $0$ contribution to $R$.
  - Inner trimer turns: $2hn$ upward bichromatic faces ($\{0,1\},\{3,1\}$) + $2hn$ downward rainbow faces ($\{0,3,1\} \to \{\tilde{0},\tilde{0},1\}$) give $\frac{2}{3}(1+u)hm + \frac{2}{3}(1-u)hm = \frac{4}{3}hm$ swaps (identically $u$-independent!), contributing $\frac{8}{3}hm$ to $\mathbb{E}D$ and $+v = e_2 - \frac{1}{3}$ each to $R$ (since $\Delta K = (-1,-1,0)$ centered is $(-1/3, -1/3, +2/3)$). Thus $\rho = \frac{(4/3)h}{6(1-h)+(8/3)h}$ is exact in both magnitude and sign.
- **Swap null on unequal margins:** Exact $\frac{1}{2}\operatorname{Var}(D) + \operatorname{Var}(J) = 3\mathbb{E}\|R - \mathbb{E}R\|^2$ (hence $\operatorname{Var}(J) \le 3\mathbb{E}\|R - \mathbb{E}R\|^2$) and $\mathbb{E}J = 0$ hold for arbitrary bin sizes. On $\{|D - \mathbb{E}D| \le \omega_n \sqrt{\mathbb{E}D}\}$, the perturbation $\rho(D - \mathbb{E}D)v$ has squared norm $o(b\,\mathbb{E}D)$ since $h = o(b)$, and $b \ge m^{-1/16}$ comfortably absorbs the $O((\mathbb{E}D)^{-1/6} b^{-2})$ Fourier smoothing error on shrinking variance scales.
- **Tiny non-blocking clarity note:** In [four.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/four.md) line 23, note explicitly that $6 \mid l$ is required for exact 50/50 parity of $i+j \bmod 2$ on $c=0$, and that the 4-color residual $J_{\mathcal{T}}, A_{\mathcal{T}}$ can be read purely from the six $\{0,3,1\}$ off-diagonal residuals once initial diagonal counts are subtracted.

---

### 3. Highest-Value Finite Tests (Including Hard Local Steady Nulls)

1. **Concrete hard local steady null $S_{\mathrm{hard}}$ for the trimer code $d$:**
   - Uniform swaps at $r = 2x$ are far too weak (at $l=768, x=.388/\sqrt{n}$, $\operatorname{Var}(J) \lesssim 3 \ll m = 172$).
   - Instead, pack $M_{\mathrm{tri}} = \lfloor 2m / (1 - e^{-3}) \rfloor$ vertex-disjoint rainbow downward **nearest-neighbor lattice triangles** (just $\sim 0.1\%$ of faces!) with integrated rate $w = 1$ on each edge (site load $r = 2$, zero pair reservoirs even needed!).
   - Exact $S_3$ generator check at $w = 1$: $p_{3\mathrm{cyc}} = \frac{1}{6}(1 - e^{-3})^2 \approx 0.1505$, $p_{\mathrm{tr}} = \frac{1}{6}(1 - e^{-6}) \approx 0.1663$, $\mathbb{E}[K_{01}] = \frac{1}{3}(1 - e^{-3}) \approx 0.3167$ per triangle. Hence $S_{\mathrm{hard}}$ matches $\mathbb{E}[K]$ **exactly** to $O(1)$ while producing
     $$\mathbb{E}_{S_{\mathrm{hard}}}[J^2] = (1 - e^{-3})m \approx \mathbf{0.950\,m}\ \text{(vs. }1.00\,m\text{ for }B\text{)}, \qquad \mathbb{E}_{S_{\mathrm{hard}}}[A] \approx \mathbf{2.10\,m}\ \text{(vs. }2.00\,m\text{ for }B\text{)}!$$
   - This is a genuinely devastating local null on $d$ (and on the 3-color hybrid!), driving massive confusion with $B$ even under a Bayes-optimal decoder on $K$.

2. **Adversarial fast local null $S_{\mathrm{hard}}^{(4)}$ tailored directly to the 4-color code:**
   - Do *not* only reuse the trimer's $S_{\mathrm{hard}}$ against the 4-color map. Build a matching nearest-neighbor fast-triangle null directly on the 4-color map: place $\Theta(m)$ disjoint bulk rainbow triangles (half $\{0,1,2\}$, half $\{3,1,2\}$, rate $w = 1$) matching $\mathbb{E}[K]$ in the bulk plus disjoint inner $\{0,3,1\}$ triangles/edges matching the trimer block. This matches the entire 4-color mean table $\mathbb{E}[K]$ and generates $\widetilde{J}^2 \approx 3m$, yet its merged $\widetilde{A}_{\mathrm{cent}}$ blows up to $\Theta(m)$ while all three pure-turn classes keep $\widetilde{A}_{\mathrm{cent}} = O_p(hm)$, cleanly demonstrating why the 4th color succeeds.

3. **Crucial finite-size choice — avoid testing the nested scales at $m = 172$!**
   - At $l = 768, x = 0.388/\sqrt{n}$, $m = 172$ is too tight to separate three nested scales cleanly ($hm \approx 17$ for $h = 0.1$ leaves $A$ and $J^2$ cramped).
   - **Recommended regime:** run the head-to-head 4-class finite test at larger $m$ while keeping $nx^2 = O(1)$, e.g. **$l = 1536$ or $3072$ with $x = 1/\sqrt{n}$** ($nx^2 = 1$, $m = 887$ or $1774$, $6 \mid l$):
     - *4-color code* ($h \approx 0.08\text{--}0.10$): gives $hm \approx 140\text{--}180$ (right at T41's proven $\sim 90\%$ trimer sweet spot) while keeping $m/(hm) \approx 10\text{--}12\times$ separation between $\widetilde{J}^2 \sim 3m$ and $\widetilde{A}_{\mathrm{cent}} \sim \frac{8}{3}hm$.
     - *3-color slow-null hybrid* ($f \approx 0.04\text{--}0.06$): gives $3fm \approx 210\text{--}320$ vs. $m = 1774$ (clean $6\text{--}8\times$ variance separation between $U$ and $B$), passing against $S_{\mathrm{unif}}$ ($r = 2x$) and **failing** against $S_{\mathrm{hard}}$ ($r = 2$), empirically pinpointing the $r_n$ threshold.

4. **Cheap deterministic & small-lattice pre-checks:**
   - Exact $l=6$ checks of (i) $\operatorname{Var}(J) \le \frac{9}{4} e^{2r} r\,\mathbb{E}D$ across local swap graphs with varying $r$, (ii) exact $u$-independence of $\mathbb{E}[\tilde{R}]$ on the 4-color map, and (iii) exact bulk-subtraction cancellation on single-hit paths.

----Gemini Neon
