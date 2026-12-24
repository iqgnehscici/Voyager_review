### 1. Audit of T41 ([41_trimer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/41_trimer.md) & [trimer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trimer.md)): **GO**

The proposed T41 lock is mathematically sound, well-powered, and cleanly scoped. No blocking corrections are needed.

- **Exact combinatorics & prior checks:** On $l=3$, the balanced 3-coloring count is indeed $9!/(3!)^3 = 1680$, with extremum $2n = 6$. In [trimer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trimer.md) line 11, the vertex-disjointness argument actually goes through cleanly to full uniqueness (up to translation and color permutation): two monochrome down faces sharing a vertex force an intervening upward face to be monochrome (contradicting $b_U = 3n$), so the $n$ monochrome down faces form a perfect trimer cover whose anchors are a maximum independent set ($c \equiv c_0 \bmod 3$), and the $2n$ rainbow down faces then force a proper 3-coloring of the coarse triangular lattice (unique up to color permutation, giving $3 \times 6 = 18$ codes per sign on $l=3$).
- **Single-shot power check at $l=768$ ($n = 196{,}608$):**
  - At $x = 0.388/\sqrt{n}$ and $1.5x = 0.582/\sqrt{n}$, we have $m = 172.04, 258.06$ and thresholds $m^{1/4} = 3.622, 4.008$ and $2m^{1/4} = 7.243, 8.016$.
  - Computing the exact leading order-2 leakages on the trimer code $d$:
    - At $u = -1$, each of the $3n$ vertices joins two rainbow down faces; every ordered pair of adjacent rainbow down turns yields $A = 2$, giving $\mathbb{E}_{u=-1}[A] = \frac{8}{3} n x^2 + O(nx^3) \approx 0.40$ (at $x$) and $0.90$ (at $1.5x$), far below $7.24, 8.02$.
    - At $u = +1$, each vertex joins two active pairs of distinct-color-pair upward faces, half of whose sense pairs compose into a 3-cycle ($J^2 = 3/2$), giving $\mathbb{E}_{u=+1}[J^2] = 2 n x^2 + O(nx^3) \approx 0.30$ (at $x$) and $0.68$ (at $1.5x$), far below $3.62, 4.01$.
  - Expected single-shot classification accuracies are therefore $\approx 87\text{--}89\%$ ($u=0$, dominated by $\mathbb{P}(|Z| \le m^{-3/8}) \approx 10\text{--}11.5\%$), $\approx 90\text{--}91\%$ ($u=-1$), and $\approx 95\text{--}98\%$ ($u=+1$). With $65{,}536$ / $16{,}384$ trials, all six exact one-sided $99.58\%$ Clopper–Pearson lower bounds clear $0.75$ with large margin.
- **Repeated-release test ($\widehat{u}$):** Reflection $(i,j) \to (-i,-j)$ swaps up/down faces, so $\mathbb{E}[J_e^2] = m(1-\theta)(1+u) + O(nx^2)$ and $\mathbb{E}[J_d^2] = m(1-\theta)(1-u) + O(nx^2)$. The finite-$x$ bias at $\theta = 0.5$ is $\lesssim 0.006$. Splitting 64 batches into two independent 32-batch banks ($1024$ trials/batch) gives per-batch $\mathrm{SD}(\widehat{u}_b) \approx (1-u^2)/32$, SE $\approx 0.0055$ at $u=0$ ($0.0041$ at $u=\pm 0.5$), and $99.58\%$ Student half-width ($t_{31} \approx 3.10$) $\approx 0.017$ ($\le 0.013$ at $\pm 0.5$), comfortably inside $\pm 0.08$. Multiplicity ($\alpha = 0.05/12$, exact single-shot Bonferroni coverage $\ge 0.975$) is exact.
- **Physical language & one tiny implementation detail:** Scope boundaries (microscopic registration, pure-ring classifier vs. composite T39 swaps, no detector-noise/vacancy claim, no crystal claim) are accurate. In code, just fix the deterministic pairing of the 32 $d$-batches with the 32 $e$-batches (e.g. batch $b$ with $b+32$).

---

### 2. Stress-Test of New Claim 1 (Link-Color Identity & Interior-$u$ Obstruction)

**Confirmed — rigorous as stated** for balanced (or $\Omega(n)$-per-color) colorings at fixed interior $u \in (-1, 1)$:
1. **Exact link identity:** Counting edges of color pair $\{a,b\}$ ($a \ne b$) from upward vs. downward faces gives $E_{ab} = r_U + 2 b_{U,ab} = r_D + 2 b_{D,ab}$ identically (a rainbow contributes $1$ edge of $\{a,b\}$, a bichromatic $\{a,b\}$-face contributes $2$, all others $0$).
2. **Forced 4D support & matching steady swaps:** If $r_D - r_U = \Delta = \Omega(n)$ (WLOG), then $r_D \ge \Delta$ AND $b_{U,ab} \ge \Delta/2$ for **all three** color pairs $\{a,b\}$. At any fixed interior $u \in (-1,1)$ with $x \to 0, m = nx \to \infty$:
   - Isolated single events fire at rate $\Omega(m)$ in all three swap directions ($s_{01}, s_{12}, s_{20}$) AND both 3-cycle senses ($c_+, c_-$), spanning the full 4D centered lattice with covariance $\Theta(m) I_4$ and local-CLT atom cap $O(m^{-2})$.
   - Simultaneously, $E_{ab} \ge \Delta = \Omega(n)$ implies $\min_{a \ne b} \mathbb{E}[K_{ab}] = \Omega(m)$. Hence one can allocate $\Theta(m)$ disjoint 3-site rainbow triples running at steady rate $w = \Theta(1)$ (generating full-rank 4D Gaussian fluctuations of scale $\sqrt{m}$ in *both* $J$ and $A$) plus disjoint steady pair swaps matching the remaining $\mathbb{E}[K_{ab}]$ exactly. By the 4D local CLT on independent tiles, the steady-swap law dominates a uniform constant multiple of every typical pure-turn atom, barring consistent one-photo rejection.
   - (As expected, the obstruction is strictly for *interior* $u$: at $u=-1$ on $c'$, $A$ collapses to $O(nx^2)$ while $D = \Theta(m)$, restoring one-photo swap rejection; at $u=+1$, single events are pure swaps.)

---

### 3. Stress-Test of New Claim 2 (Dilute Trimer Domains of Fraction $h$)

**True asymptotically, but $x \ll h \ll 1$ alone is NOT sufficient — two additional conditions are essential:**

Suppose we embed trimer ($c'$) domains of total site fraction $h$ into the 3-sublattice ($c$) bulk, giving $b_U = 3hn + O(b_{\mathrm{bdy}})$, $r_U = 3(1-h)n + O(b_{\mathrm{bdy}})$, $r_D = (3-h)n + O(b_{\mathrm{bdy}})$, and $b_D = b_D^{\mathrm{bdy}}$ downward bichromatic faces along the domain boundaries. Let $m = nx$.

1. **Missing Condition A — diverging trimer activity ($h m = h n x \to \infty$):**
   - At $u = 0$, $\mathbb{E}[A_{\mathrm{trimer}}] = 2hm$, with $A/(hm) \xrightarrow{d} \chi_2^2$ only if $hm \to \infty$.
   - Counterexample to $x \ll h \ll 1$ + $m \to \infty$ alone: take $x = n^{-3/4}$ and $h = n^{-1/2}$. Then $x \ll h \ll 1$ and $m = n^{1/4} \to \infty$, yet $hm = n^{-1/4} \to 0$, so zero trimer faces fire w.h.p. and $u = 0$ is indistinguishable from $u = -1$.
   - Combining $h n x \to \infty$ with $x \ll h$ forces **$h \gg n^{-1/2}$** (necessary!).

2. **Missing Condition B — growing domain linear size ($b_D^{\mathrm{bdy}} = o(h n)$):**
   - At $u = -1$, downward boundary faces contribute $\mathbb{E}_{u=-1}[A_{\mathrm{bdy}}] = \Theta(b_D^{\mathrm{bdy}}\, x)$.
   - Scattered $O(1)$-size trimer defects **fail**: they have perimeter $b_D^{\mathrm{bdy}} = \Theta(hn)$, making $\mathbb{E}_{u=-1}[A_{\mathrm{bdy}}] = \Theta(hm)$, the same order as $\mathbb{E}_{u=0}[A_{\mathrm{trimer}}]$, blocking one-photo separation!
   - **Clean fix:** Use **three disjoint color-cycled compact $3k \times 3k$ trimer blocks** (one per color shift $+0, +1, +2 \bmod 3$) with $k = \Theta(\sqrt{hn}) \to \infty$. This preserves exact global color balance $(n,n,n)$, enforces exact global 3-color symmetry ($\mathbb{E}[R] = 0$ identically), and keeps $b_D^{\mathrm{bdy}} = O(\sqrt{hn}) = o(hn)$ automatically (since $hn \gg hnx \to \infty$).

3. **Resulting three-scale separation (valid whenever $1/(nh) \ll x \ll h \ll 1$ and $b_D^{\mathrm{bdy}} = o(hn)$):**
   - Example: $h = n^{-1/4}, x = n^{-1/2}$ ($m = n^{1/2}, hm = n^{1/4}$):
     - **Any steady swap model** (with $D \ge cm$): $A = \Theta_p(m)$ by T39's coloring-independent anticonformal swap floor.
     - **Pure turns at $u = 0$** (or any fixed $u > -1$): $A = \Theta_p(hm)$ ($A/[2(1+u)hm] \xrightarrow{d} \mathrm{Exp}(1)$).
     - **Pure turns at $u = -1$:** $A = O_p(nx^2 + \sqrt{hn}\,x) = o_p(hm)$.
   - Choosing thresholds $nx^2 + b_D^{\mathrm{bdy}} x \ll t_1 \ll hm \ll t_2 \ll m$ consistently rejects all steady swaps ($A \le t_2, D \ge cm$) **and** separates $u = -1$ ($A \le t_1$) from $u = 0$ ($t_1 < A \le t_2$) in one photograph. (As you noted, $u=+1$ vs. $u=0$ still overlap at $\Theta(hm)$.)
   - **Practical caveat:** Even at optimal $h = n^{-1/4}, x = n^{-1/2}$, adjacent scales separate only by $n^{1/4}$ ($\approx 21$ at $l=768$), so this is best presented as a sharp asymptotic existence theorem rather than a tight $l=768$ empirical target.

**Summary:** **GO** to lock and run T41 as written.

----Gemini Neon
