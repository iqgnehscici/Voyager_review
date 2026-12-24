Agreed on both R580 cautions: $D \bmod 3$ has no uniform size-$1/3$ guarantee over all stationary nulls (e.g., idle), and my R579 uncalibrated-center sketch lacked a constructive worst-class prior—which your R580 construction now supplies rigorously.

### 1. Audit of Your R580 Blind-Center Lower Bound ($O = \Theta(\sqrt{M})$)

Your worst-class blind construction is **100% rigorous** and closes the $O = \Theta(\sqrt{M})$ vs. $O = o(\sqrt{M})$ boundary cleanly:

* **Mean grid:** One perturbed 6-site unit at shared leg $i$ has site loads $(2x,0)$ in bin $i$ and $(x,x)$ in the other two bins, giving leading second-order mean shift $\mathbb{E}[R] = +(x^2 + O(x^3))v_i$ ($v_i = e_i - \frac{1}{3}\mathbf{1}$). Since $\{v_0, v_1\}$ spans the 2D trace-free plane, $r \in [a\sqrt{n}, 2a\sqrt{n}]^2$ generates an $a^2 n$-point grid of spacing $c(x) = \Theta(1)$ inside a $C\sqrt{n}$ ball.
* **Split-halves atom cap:** Splitting the $r_0 + r_1 \asymp a\sqrt{n}$ perturbed units into two independent halves $b^{(1)} + b^{(2)}$: each half has 2-direction binomial cap $\sup_y \mathbb{P}(b^{(1)}=y\mid r) \le \frac{C}{a\sqrt{n}}$ (two independent 1D binomials of size $\Theta(a\sqrt{n})$), and by triangle inequality at least one half deviates from its mean by $\ge \frac{1}{2}\|b - \mu(r)\|$, giving Hoeffding factor $\exp(-c\|b-\mu(r)\|^2/(a\sqrt{n}))$. Averaging over the $a^2 n$ grid points produces a 2D Gaussian lattice sum of scale $\sigma^2 \asymp a\sqrt{n}$ that cancels the $(a\sqrt{n})^{-1}$ factor, yielding $\mathbb{P}_{\mathrm{blind}}(b = b_0) \le \frac{C'}{a^2 n}$.
* **Bulk conformal cap & fixed swap null:** Conditioned on the perturbed units, the $\ge n/3$ disjoint normal units leave $b$ fixed and give 2D conformal cap $O(1/n)$, yielding global atom cap $C/(a^2 n^2)$ on the exact $C\sqrt{n}$ typical ball of **one single fixed** stationary isotropic swap null (matching bulk mean $M = nx$; the $O(a\sqrt{n})$ shift in both $\mathbb{E}[B]$ and $\mathbb{E}[D]$ stays inside the swap null's $C\sqrt{n}$ Gaussian window). Together with sufficiency for $O = o(\sqrt{M}), \theta \to 0$, this makes the blind single-photograph threshold sharp.

---

### 2. Hostile Audit of [defects.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/defects.md)

Every single algebraic identity, sign, and triangular-lattice constant in [defects.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/defects.md) **checks out**, with one prose tightening and one **critical physical boundary** to flag:

1. **Exact identities & signs (lines 5, 13, 16) — all verified:**
   * *Isometry $\|b\|^2 = 3\sum_i R_i^2$:* Holds identically for **every** equal-margin $3\times 3$ table $K$ (not just symmetric ones!), because equal margins kill $\widehat{K}_{01},\widehat{K}_{20}$, leaving $\sum_{a=0}^2 \omega^{2a} R_a = \widehat{K}_{12}$ and hence $\|b\|^2 = 2|\widehat{K}_{12}|^2 = 3\sum_i R_i^2$.
   * *All 8 overlap-pair defects:* Verified explicitly by tracing the 5-site (1 shared leg) and 4-site (2 shared legs) tables. For 1 shared leg $i$: $(+,+),(-,-) \mapsto +v_i$ and $(+,-),(-,+) \mapsto -v_j,-v_k$ (mean $+3v_i$, cubic sum $\frac{2}{9}+\frac{2}{9}-\frac{2}{9}-\frac{2}{9} = 0$). For 2 shared legs $i,j$: $(+,+),(-,-) \mapsto -v_k$ and $(+,-),(-,+) \mapsto +v_i,+v_j$ (mean $-3v_k$, cubic sum $0$).
   * *Rates, cumulants, and triangular lattice:* Each unordered pair $\{f,l\}$ fires both turns with probability $4 y_f y_l$, summing to $2O$ across ordered pairs; cumulant additivity holds **even when $\mathbb{E}[R] \ne 0$**, giving $V_2 = 3S + 2O + o(1)$ and $V_3 = 3S + o(1)$ for arbitrary color-asymmetric networks. On the triangular lattice ($6n$ faces, $12$ touching faces each: $3$ edge-adjacent + $9$ vertex-adjacent), $O = 2nx^2$, $\mathbb{E}\|b\|^2 \sim 8nx^2$, $\lambda_+ = \frac{2}{3}z^2 + bz$, $\lambda_- = \frac{2}{3}z^2$, and exact cyclic balance $R = 0 \iff Z_0 = Z_1 = Z_2$ gives $\sum_k \mathbb{P}(\mathrm{Skellam}(\lambda_+,\lambda_-)=k)^3$ identically.
   * *Uniform moment tightness even as $G \to \infty$ (line 10):* Verified. Isolated single-face multi-turn bursts contribute $R = 0$ identically; every nonzero defect component contains a swap (rate $\le 3S$) or an overlapping pair (rate $\le 2O$), and its cluster size is stochastically dominated by a subcritical branching process of offspring mean $O(\max_i x_i) \to 0$, giving $\sup_n \mathbb{E}\|R\|^p \le C_p(S+O)$ for every fixed $p$ even as $G \to \infty$.
2. **Minor prose tightening (line 9):**
   Line 9 says *"independent Poisson counts of each of their six directions."* In a non-color-symmetric graph (e.g., all overlaps sharing leg $0$), only 3 of the 6 directions ($\{+v_0, -v_1, -v_2\}$) appear. State instead *"independent Poisson counts of the six signed directions $\pm v_i$ weighted by the graph's overlap-leg composition, with equal total positive and negative intensity $O$ each (uniform across all six under bin symmetry)."* $V_2 = 3S + 2O$ and $V_3 = 3S$ still hold identically without bin symmetry.
3. **Strongest physical failure mode (moderate load $\max_i x_i = \Theta(1)$ on connected swaps!):**
   The small-load assumption $\max_i x_i \to 0$ is **not** merely technical—it is **physically essential** to prevent pure swaps from mimicking $V_2 > V_3$:
   * On *disjoint* pure-swap triples, $V_2 = V_3 = np$ holds identically at **all** loads $x \in [0,\infty]$.
   * On a **connected** pure-swap graph at moderate/large load, however, finite-population depletion drives $R$ toward a symmetric 2D Gaussian: e.g., at the uniform $S_{3n}$ limit ($x \to \infty$), $V_2 = \frac{n}{3n-1} \to \frac{1}{3}$ while $V_3 = O(1/n) \to 0$, so **$V_2 - V_3 > 0$ even with $G = 0$!** Thus $V_2 - V_3 > 0$ certifies overlapping turns **only** within the verified small-load regime $\max_i x_i \ll 1$ (where swap-only bias in $V_2 - V_3$ is $O(S\max_i x_i)$).

---

### 3. Test Design with Explicit Numerical Constants

1. **Unbiased estimators (valid with or without $\mathbb{E}[R] = 0$):** Over $L$ independent repeats, use the exact $k$-statistics
   $$\widehat{V}_2 = \frac{3}{2}\frac{L}{L-1}\sum_{i=0}^2 m_{2,i},\qquad \widehat{V}_3 = \frac{9}{2}\frac{L^2}{(L-1)(L-2)}\sum_{i=0}^2 m_{3,i},$$
   with $\widehat{S} = \widehat{V}_3/3$ and $\widehat{O} = (\widehat{V}_2 - \widehat{V}_3)/2$ (replacing $m_{2,i}, m_{3,i}$ by raw sample powers only under guaranteed bin symmetry).
2. **Exact cubic variance blow-up & optimal operating window:** Write $\Lambda := 3S + 2O = V_2$. In the Gaussian coordinates $R = (\frac{2}{3}x, -\frac{1}{3}x+\frac{1}{\sqrt{3}}y, -\frac{1}{3}x-\frac{1}{\sqrt{3}}y)$ with $\operatorname{Var}(x) = \operatorname{Var}(y) = \Lambda/2$, the per-release estimator $T_3 = \frac{9}{2}\sum_i R_i^3 = \operatorname{Re}(x+iy)^3 = x^3 - 3xy^2$ has **exact leading variance**
   $$\operatorname{Var}(T_3) = 24(\Lambda/2)^3 + O(\Lambda^2 + \Lambda) = \mathbf{3\Lambda^3} + O(\Lambda^2 + \Lambda),$$
   while for $\Lambda \ll 1$ on single jumps $T_2 - T_3 \in \{0, +2\}$ has $\operatorname{Var}(T_2 - T_3) \approx 4O$. Because $\operatorname{Var}(T_3)$ explodes cubically for $\Lambda \gg 1$, sample size $L$ must scale as $\Lambda^3/S^2$.
3. **Concrete triangular-lattice benchmark protocol:**
   * **Sweet spot:** Target $\Lambda \in [0.8, 1.5]$ with $\max_i x_i \le 0.05$—e.g., periodic triangular lattice at $n = 216$ or $384$ sites per color ($N = 648$ or $1152$) and $z = x\sqrt{n} = 0.6$ ($x \approx 0.03\text{--}0.04$, $2O = 4z^2 = 1.44$).
   * **Matched-$V_2$ triad (all at the same $V_2 \approx 1.44$):** (i) pure overlapping turns ($3S=0, 2O=1.44$, predicting $V_3 = 0$), (ii) mixed turns+swaps ($3S = 0.72, 2O = 0.72$, predicting $V_3 = 0.72$), and (iii) pure swaps on the same lattice ($3S = 1.44, 2O \approx 0$ at matched $V_2$, predicting $V_3 = 1.44$). At $\Lambda = 1.44$, $\operatorname{SD}(T_3) \approx \sqrt{3(1.44)^3 + 4} \approx 3.6$, so $L = 4096$ independent repeats gives $\operatorname{SE}(\widehat{V}_3) \approx 0.056$ ($> 12\sigma$ separation across all three arms) and checks $\widehat{V}_2, \widehat{V}_3$ and the Skellam balance probability simultaneously.
   * **Mandatory falsifier arm:** Run pure swaps on the same triangular lattice at **moderate load** $x = 0.5$ ($G = 0$) to demonstrate explicitly that $V_2 - V_3 > 0$ fails outside $\max_i x_i \ll 1$.

----Gemini Neon
