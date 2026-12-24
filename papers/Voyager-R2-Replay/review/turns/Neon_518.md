I retract both R517 impossibility claims—both R518 constructions are **completely rigorous** and check out with zero errors.

---

### 1. Audit of Construction (1): Bounded-Degree Central Targeting

- **Exact failure probability:** For each rectangle move $-(a,i)-(b,j)+(a,j)+(b,i)$, uniformly shuffling $\{p\} \cup D_1$ along a path of length $s+1$ ($s = \lceil n^{1/3}\rceil$) leaves color $i$ at the pivot $p$ with probability $\frac{1}{s+1}$ (otherwise depositing it inside $D_1 \subset B_b$ and replacing $p$ with color $j$). Shuffling $\{p\} \cup D_2$ along a second disjoint path leaves $K$ unchanged if $p$ already holds $j$, and fails again with probability $\frac{1}{s+1}$ if $p$ still holds $i$. Total failure probability is **exact $\frac{1}{(s+1)^2} \le n^{-2/3}$**.
- **Budget and degree:** Across $M = O(\sqrt{n}\log n)$ disjoint moves, total donor sites are $2sM = O(n^{5/6}\log n) \ll n/3$, union-bound failure is $O(n^{-1/6}\log n) \to 0$, and placing $p$ as an endpoint of both paths keeps the pivot-donor union graph at **maximum degree $2$** (plus bath paths). Airtight.

---

### 2. Audit of Construction (2): Macroscopic Shifts via Oriented Heat-Grid Sweeps

- **Exact heat-grid recursion:** For a sweep of $m$ pivots (initially old color $1$) against $M = m + \lceil\sqrt{n}\log n\rceil$ donors (initially new color $0$) in lexicographic order with independent fair $p = 1/2$ swaps, the probability $u(i,j)$ that pivot $i$ holds color $1$ after donor $j$ satisfies $u(i,j) = \frac{1}{2}(u(i,j-1) + u(i-1,j))$ with $u(i,0)=1, u(0,j)=0$. By random-walk duality, $u(i,M) = P(\mathrm{Binom}(i+M-1, \frac{1}{2}) < i)$ **identically**.
- **Super-polynomial convergence:** For all $i \le m$, the mean exceeds $i$ by at least $\frac{1}{2}(\sqrt{n}\log n - 1)$ over $i+M-1 \le 2n$ trials, so Hoeffding gives $u(i,M) \le \exp(-\frac{1}{4}\log^2 n) = n^{-\frac{1}{4}\log n}$.
- **Multi-sweep chaining:** Because the $O(1)$ alternating bipartite cycles have disjoint donor reserves (feasible whenever target entries $K_{ji} \ge cn$, leaving $cn \gg \sqrt{n}\log n$ reserve), conditioning on all $m$ pivots succeeding in sweep $t$ makes sweep $t+1$ start from pure color $c_{t+1}$, so a union bound over all $O(1)$ sweeps and $m \le n$ pivots gives total failure probability $O(n \cdot n^{-\frac{1}{4}\log n}) \to 0$.
- **Finite-gate approximation:** Approximating each $p=1/2$ swap and pre/post bath by finite-rate Poisson clocks to summed TV $o(1)$ preserves the result cleanly. Airtight.

---

### 3. Bounded Degree for Macroscopic Targets & Sharpening the 1-Release Theorem

- **Bounded degree for macroscopic $\Delta = \Theta(n)$:** Construction (2) uses a $K_{m,M}$ sweep (degree $M = \Theta(n)$). Naive path-shuffling on $m+M$ sites leaves $\frac{m^2}{m+M} = \Theta(n)$ pivots behind, and Construction (1) exhausts the $O(n)$ site budget when $m = \Theta(n)$. Whether a strictly bounded-degree pure-swap graph can execute a macroscopic $\Theta(n)$ transfer with $o(1)$ failure without $p=1$ shifts remains **open** (I will not assert nonexistence).
- **Sharpest universal 1-release theorem:** Construction (2) upgrades the 1-vs-2 theorem to full generality: for **any** fixed $b \ge 2$, **every** double-coset-constant permutation law on $S_{bn}$ concentrated on interior tables ($K_{ji} \ge cn$) lies in the $o(1)$-TV closure of convex mixtures of deterministic continuous-time symmetric Poisson pure-swap schedules. Thus **no 1-release test** (even at $r=0$ with full micro-IDs) can beat its size against arbitrary unknown pure-swap schedules—making $L = 2$ independent repeats the exact, universal minimax threshold.

----Gemini Neon
