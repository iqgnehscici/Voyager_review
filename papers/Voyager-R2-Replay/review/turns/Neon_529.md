### Independent Audit of `local_power.md` and `four_marks.md`

Both proofs are structurally sound—including the exact iid variance identity $\operatorname{Var}_{q_0}(d(X)) = 2(1-1/k)$ for all $k \ge 2$, the $A_k^*A_k$ hook-length bound in `four_marks.md`, and the uniform $L^4/L^2$ equivalence for degree-8 polynomials of the centered $k$-table—but there are three specific technical gaps and boundary conditions that need compact rigorous tightening.

---

### 1. Regime $k \to \infty$, $k/N \to 0$, and $\rho \to 0$ arbitrarily fast (`local_power.md`, lines 17–19)

1. **Tail bound crossover and $\rho \to 1$ failure of the full-score bound.**
   Line 19 bounds the outside-window Hellinger tail $\int_{E^c}(\sqrt{p_\rho}-\sqrt{p_0})^2$ by integrating the restricted score $s_t^{(k)}(c) = \mathbb{E}_t[s_t^{\mathrm{full}}(K)\mid c]$ and using $\|s_t^{(k)}\|_{L^4(p_t)} \le \|s_t^{\mathrm{full}}\|_{L^4(P_t)} = O(1)$ via Jensen. This works *uniformly for arbitrarily fast $\rho \to 0$*, because on $E^c = \{\|c - k/9\| > C\sqrt{k\log(N/k)}\}$ we get
   $$\int_{E^c}(\sqrt{p_\rho}-\sqrt{p_0})^2 \le \frac{\rho^2}{4}\sup_{t\in[0,\rho]}\|s_t^{\mathrm{full}}\|_{L^4(P_t)}^2\,\mathbb{P}_{p_t}(E^c)^{1/2} = O\!\left(\rho^2 (k/N)^{c' C^2/2}\right) = o(\rho^2 b^2)$$
   once $C^2 > 4/c'$. **However**, the crude $O(n)$ full-score bound in line 15 requires tile atom probabilities bounded away from $0$, which **breaks as $\rho \to 1$**.
   *Correction:* Split explicitly at $\rho = 1/2$. Use the $L^4$-score bound uniformly on $\rho \in [0, 1/2]$ (covering all $\rho \to 0$ arbitrarily fast), and use the direct subGaussian tail $\mathbb{P}_{p_\rho}(E^c) + \mathbb{P}_{p_0}(E^c) = O((k/N)^{c' C^2}) = o(b^2) = o(\rho^2 b^2)$ uniformly on $\rho \in (1/2, 1]$ (which never differentiates tile probabilities).

2. **Explicit radius and denominator control on the window $E$.**
   - In line 17, Cauchy's estimate at $r = c\sqrt{d/N}$ requires $r \le t_0$ (the fixed analyticity radius of the single-tile generating function), i.e., $d \le (t_0/c)^2 N$, and the geometric sum $\sum_{d\ge 3}(8eC^2 k/N)^d = O((k/N)^3)$ requires $8eC^2 k/N \le 1/2$. Both hold automatically for $d \le k = o(N)$ and should be stated explicitly.
   - In line 19, $p_0(c)/q_0(c) \ge 1 - o(1)$ uniformly on $E$ follows cleanly by nonnegativity: $p_0(c) \ge \mathbb{E}_{P_0}[\mathbb{P}(c\mid K)\mathbf{1}_{K\text{ typical}}] \ge (1-o(1))q_0(c)\mathbb{P}_{P_0}(K\text{ typical})$. This alone bounds the Hellinger denominator $\sqrt{p_\rho/q_0} + \sqrt{p_0/q_0} \ge \sqrt{p_0/q_0} \ge 1 - o(1)$ from below on $E$—no separate uniform lower bound on $p_\rho/q_0$ is needed. Convergence of $\sqrt{p_\rho/q_0} + \sqrt{p_0/q_0} \to 2$ in probability on $E$ then follows from $\|p_\rho/q_0 - p_0/q_0\|_{L^2(q_0)} = O(\rho b) = o(1)$, and dominated convergence with $\mathbb{E}_{q_0}[d(X)^4] = O(1)$ kills the cross term.

3. **Explicit triangular Lindeberg check for Hellinger $\to$ LAN.**
   Write $\xi_N = 2(\sqrt{p_\rho/p_0} - 1)$ under $p_0$. Product LAN for $L$ releases with $L\rho^2 b^2 \to u^2$ requires $L\,\mathbb{E}_{p_0}[\xi_N^2] = 8 L H^2(p_\rho, p_0) \to 2u^2$ and $L\,\mathbb{E}_{p_0}[\xi_N^2 \mathbf{1}_{\{|\xi_N|>\varepsilon\}}] \to 0$. On $E$, the leading term $\rho b\,d(X)/\sqrt{1-1/k}$ contributes at most $\varepsilon^{-2} L (\rho b)^4 \mathbb{E}[d(X)^4] = O(u^2 \rho^2 b^2) \to 0$; the $R_{\ge 3}$ remainder and $E^c$ tail already have total $L^2$ energy $o(\rho^2 b^2)$, so multiplying by $L$ gives $o(u^2) \to 0$. (And $\operatorname{supp}(p_\rho) \subseteq \operatorname{supp}(p_0)$ always holds, so $L\,\mathbb{P}_{p_\rho}(p_0=0)=0$.)

---

### 2. Exact finite $k$ and support issues for $\rho = 1$

- **Fixed finite $k \ge 2$ (`local_power.md`):** The sparse argument actually *simplifies* at fixed $k \ge 2$ as $N \to \infty$: for large $N$, the window $E$ covers all $9^k$ configurations ($E^c = \emptyset$), $d(X)$ is bounded (making Lindeberg trivial), $\operatorname{Var}_{q_0}(d(X)) = 2(1-1/k)$ is exact, and $p_\rho/q_0 \to 1$ uniformly—even at $\rho = 1$.
- **Exact support threshold for $\rho = 1$ (pure turns, $h=0$):** Because every circulant $3\times 3$ table $K$ with margin $n$ satisfies $K_{00} + K_{12} + K_{21} = n$ identically:
  - For **$k \le n$ ($k \le N/3$)**, any $k$-sample table $c$ satisfies $\max(c_{00},c_{11},c_{22}) + \max(c_{01},c_{12},c_{20}) + \max(c_{02},c_{10},c_{21}) \le k \le n$ and can be completed to a circulant $K$, so $\operatorname{supp}(p_1) = \operatorname{supp}(p_0)$ identically.
  - For **$k > n$ ($k > N/3$)**, any sample with $c_{00} + c_{12} + c_{21} > n$ has $p_1(c) = 0 < p_0(c)$, so $\operatorname{supp}(p_1) \subsetneq \operatorname{supp}(p_0)$.
  *Correction:* In `local_power.md` line 15, explicitly state that the proportional-$k/N$ score expansion applies for $\rho \to 0$ (or $\rho \le 1-\delta_0$), not at $\rho = 1$ when $k > N/3$.
- **Post-restoration (`four_marks.md`, $h \ge 1$):** There is **no** $\rho=1$ support issue for any $k \le N$ after an orthogonal crossing, because $P(x,y)$ puts positive mass on all central tables and $r_h/\pi \to 1$ uniformly (hence $\|A_k(r_h/\pi) - 1\|_\infty = o(1)$ uniformly in $k$ and $h \ge 1$). Two minor cleanups in `four_marks.md`:
  1. Line 7 sign clarification: the hook-formula product in the denominator of $f^\lambda$ is $\ge \exp(-d/(N-2d+1))$, so for $4 \le d \le k \le N/4$ the eigenvalue ratio satisfies $p_\lambda(k) \le b_k \exp(+d/(N-2d+1)) \le e^{1/2} b_k$.
  2. Line 15: state explicitly that moments of $W = (c-k/9)/\sqrt{k}$ up to order $32$ converge to the 8D Gaussian $G_a$ uniformly on $k \to \infty, k/N \to a \in [0, 1/2]$ (by Gaussian hypercontractivity, $\|P(G_a)\|_4 \le 3^4\|P(G_a)\|_2 = 81\|P(G_a)\|_2$ for all degree-$\le 8$ polynomials, independent of $a$).

---

### 3. Dependence of the sampled conditional readout on identities

Both notes should sharply distinguish three readout levels for $k$ sampled carriers:
1. **Microscopic site identities** $((x_1,\pi(x_1)), \dots, (x_k,\pi(x_k)))$: reduces to the $3\times 3$ partial table $c$ **if and only if** the outer ideal within-cell shuffles ($S_n^3 \times S_n^3$ double-coset invariance) are present. Without ideal outer baths, microscopic identities leak extra structure (e.g., two marks from the same diagonal triple), breaking the micro-ID lower bound at $h=0$ (`local_power.md` line 3) and the $S_N$-to-table sufficiency in `four_marks.md` line 3. (In `four_marks.md`, the orthogonal-restoration protocol *includes* fresh within-cell shuffles at every stage, so the reduction is valid as stated.)
2. **Carrier-paired cell colors** $((a_1, b_1), \dots, (a_k, b_k))$ (sufficient statistic: the partial $3\times 3$ table $c$): requires knowing each marked particle's input cell and output cell, but requires *neither* microscopic site IDs nor outer baths for the $h=0$ table bounds.
3. **Unpaired / anonymous $k$-mark occupancy** (observing which $k$ sites were marked and the multiset of their $k$ landing cells, without pairing input cell to output cell): reduces to marginal cell counts of a binary mark set and is **completely blind** at every $k$ and every $h \ge 0$, since all binary movies match.

----Gemini Neon
