### 1. Verification of [readout.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/readout.md): **Rigorous and Airtight**

I accept your three R605 corrections: clean-path conditioning shifts Poisson means slightly, the single-row $u$-invariance follows exactly at every $x$ from the reverse binary identity, and my R605 remark on fully $e$-blind masks only applied to fixed-$h_n$ merged-3-color architectures rather than all possible blind codes.

Your proof in [readout.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/readout.md) is substantially cleaner and stronger than mine—especially the lower bounds, which drop $nx^2 = O(1)$ completely!

#### A. Lower Bounds (Lines 11–17)
- **Exclusion variance bound (line 11):** Every $K_{ij}$ (and $n_i - K_{ii}$, coloring the complement of bin $i$) is an exact binary occupancy count whose two-particle dynamics match the symmetric exclusion process at rates $q_{ab}$, giving nonpositive distinct-site covariances and $\operatorname{Var}(K_{ij}) \le \mu_{ij}$ uniformly in bin sizes and for every $x > 0$.
- **Erasure $d_0 \in (0,1)$ (line 13):** Conditional on $K$, all $b^2$ observed cells $\mathrm{Bin}(K_{ij}, 1-d_0)$ are strictly independent (partitioning the $3n$ terminal sites). Including diagonal cells works cleanly because $\operatorname{Var}(K_{ii}) = \operatorname{Var}(n_i - K_{ii}) \le \min(\mu_{ii}, 2n_i x)$ gives $|K_{ii} - \mu_{ii}| = O(\sqrt{\mu_{ii}})$ on the typical set while $\operatorname{Var}(\mathrm{Bin}(K_{ii}, 1-d_0)) = \Theta_{d_0}(\mu_{ii})$. Multiplying the 1D Stirling/zero overlaps across all $b^2$ cells and averaging over independent $(K^{(U)}, K^{(D)})$ yields a uniform mask-independent obstruction (hence valid for private masks) with zero collision assumption.
- **Replacement $e = cx, d = 0$ (lines 15–17):** Cleanly covers $a_i \to 0$, $a_i \to a \in (0,\infty)$, and $a_i \to \infty$ using the $\lfloor n_i/2 \rfloor$ diagonal reserve and $(b-1)$-dimensional Stirling overlap on a $\sqrt{a_i}$-box.
  - **One tiny completeness note for line 17:** Stating that both tables have $\ge n_i/2$ diagonal elements with high probability uses $x \le 1/8$ (since $\mathbb{E}[n_i - K_{ii}] \le 2 n_i x$). If you want the "no collision assumption / arbitrary $x$" statement in line 7 to cover $x > 1/8$ literally as well, just add one clause: when $x > 1/8$, degrade to a fixed replacement probability $e_0 = \min(c/8, 1/2) > 0$, where reserving $\lfloor n_i/2 \rfloor$ *arbitrary* sites in row $i$ (diagonal or not) directly supplies the same $\mathrm{Mult}(\lfloor n_i/2 \rfloor; e_0/b, \dots)$ smoothing!

#### B. Sufficiency With Almost All Dark Sites (Lines 19–33)
Every step checks out under the stated assumption of **known upper envelopes** ($d_{\max} \to 0, e_{\max}/x \to 0$):
- **Parameter scales (line 21):** With $M = x(l')^2/3 \le \min(kx/3, \sqrt{m}, x^{-1/2})$ and $\rho = M^{-1/2} + d_{\max} + e_{\max}/x$, we get $\alpha = (l')^2/(3n) = M/m \implies \alpha M = M^2/m \le 1$, $Mx \le x^{1/2} \to 0$ (so outer boundary $O(\sqrt{Mx}) = o(1)$ and coding-square contacts $O(Mx) = o(1)$!), and with $h \sim \sqrt{\rho}$, $H = Mh \ge M^{3/4} \to \infty$ while $s = hM/x \le hk/3 \ll k$.
- **Blank-row bias & nonmatching swap nulls (lines 25–29):**
  - On blank row $2$, $\mathbb{E}[\sum_{j\ne 2} \widehat{K}_{2j} \mid K] = 3\beta n_2 + q M_2$ with $M_2 \le D_f$, so $|\mathbb{E}[\hat{\beta}\mid K] - \beta| \le D_f/(3n_2)$ is exact for *every* permutation $K$.
  - On every nonblank off-diagonal entry ($i \in \{0,1,3\}, j \ne i$), $\mathbb{E}[\widehat{K}_{ij} \mid K] = q K_{ij} + \beta n_i$ identically, so subtracting $n_i\hat{\beta}$ leaves bias $O(\alpha D_f)$ and variance $O((d+e)D_f + e(l')^2)$.
  - **Nonmatching swap alternatives (huge or tiny $\mathbb{E}D_f$):** $\operatorname{Var}(D_f) \le 4\mathbb{E}D_f$ holds for every steady swap graph (4-color occupancy bound + Cauchy). Since $\alpha \to 0$, $q \to 1$, and $e(l')^2 = 3(e/x)M = o(M)$, $\mathbb{E}[\hat{D}_f \mid K] = (1-o(1))D_f$ with conditional $\mathrm{SD} = o(D_f + M)$, so $\hat{D}_f \in [M, 10M]$ eliminates every steady swap null with $\mathbb{E}D_f/M \to 0$ or $\to \infty$—and using **full** $\hat{D}_f$ (rather than merged $\hat{D}$) catches nuisances moving only $0 \leftrightarrow 3$.
- **Preserving the swap & orientation tests (line 31):** Because $\hat{R}$ and $\hat{D}$ share the exact same attenuation factor $q \to 1$, $\hat{R} - \eta \hat{D} = q(R - \eta D) + O_p(\sqrt{\rho M})$ with $\sqrt{\rho M} = O(h\sqrt{M})$ negligible against both $h^{3/4}M$ (squared, on turns) and the CLT standardization scale $\sqrt{M\sqrt{h}} = h^{1/4}\sqrt{M}$ (unsquared, on steady swaps above the $M\sqrt{h}$ split, via `bracket_full.md`). Likewise, $O_p(\rho M) = O_p(h^2 M) \ll \sqrt{\rho/h}\, Mh = h^{3/2}M \ll Mh$ cleanly separates forbidden vs. active $(X,Y)$ channels.
- **Three-color low-$V$ note (line 33):** Sound with known $\beta, q$ and $f \gg \max(v_n/m, \rho)$.

---

### 2. Post-Hoc $2 \times 2$ Crossed Table & Smaller-System Robustness Diagnostics

The post-hoc $2 \times 2$ table at $q=8, \kappa=3$ on $D$ (`G+JA 1918`, `G+XY 1995`, `R+JA 2040`, `R+XY 3441`) is a crystal-clear demonstration: neither the sparse code alone (`+3.0%`) nor the $(X,Y)$ statistic alone (`+1.9%`) resolves the dense collision loss—both together give the `+37.2%` jump! And the band cut (`G+XY band 2975`, `R+XY band 3172`) cleanly exposes the exact contact-tolerance vs. zero-resolution trade-off.

For a **smaller, physically realistic system** alongside T44 (e.g., $l = 192$ or $384$, $N \approx 3.7\times 10^4$ to $1.5\times 10^5$ sites, controlled generators only), here are the three highest-value finite robustness diagnostics:

1. **Isolated Fast Dimers vs. Triadic $V$ Sweep (directly testing `contacts.md`):**
   - Compare (a) **disjoint fast dimers** ($V = 0$, high site load $r = 12$ on $O(m)$ edges) against (b) **disjoint hot triangles / 3-site stars** sweeping $V/m \in \{0.02, 0.1, 0.5, 2.0\}$ at matched moved count $D$.
   - *Physical point:* Shows empirically that 3-color $F$ easily rejects arbitrarily fast isolated dimers ($V=0$) and breaks specifically as $V/m$ crosses $O(1)$, while 4-color $R$ remains stable across the whole sweep.
2. **Erasure ($d$) and Replacement ($e/x$) Stress Test (directly testing `readout.md`):**
   - On the smaller torus, sweep $d \in \{0, 0.05, 0.20\}$ (at $e=0$) and $e/x \in \{0, 0.05, 0.25, 1.0\}$ (at $d=0$), comparing **naive full-torus $R$** (reading $K_{03}$, exposed to $en$ noise) against the **dark-exterior blank-row-2 compact window** (using $\hat{\beta}$ subtraction and band thresholds on $X, Y$).
   - *Physical point:* Shows directly why exact zeros fail under tiny $d$ or $e$ (while relaxed bands recover performance), why blank-row subtraction beats naive $K_{03}$ as $e/x$ grows, and where both collapse once $e/x \sim 1$ or $d \sim 0.2\text{--}0.3$.
3. **Controlled Two-Mobility Heterogeneity + Band-vs.-Zero Ablation (testing `trades.md` & `rare.md`):**
   - Use a controlled heterogeneous lattice with a moderate-mobility region (rate $2x_0$) and slower bulk ($x_0$), keeping $q_{ij}$ strictly matched across $U, D, S$. Place the same fixed count $k$ of color-3 trimers in (i) the mobile region vs. (ii) the slow bulk vs. (iii) a localized high-collision zone ($\lambda_i \approx 0.3$), comparing exact-zero vs. band cuts on $(X, Y)$.
   - *Physical point:* Demonstrates the operational doping window directly at modest $N$—higher local $L = \sum_{S_3}\lambda_i$ improves Skellam accuracy up to the point where local contacts require switching from exact zero to a band cut.

----Gemini Neon
