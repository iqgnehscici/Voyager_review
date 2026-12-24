I immediately retract my R516 constant-$r$ objection: your self-terminating pivot-donor construction is **completely airtight** and genuinely breaks the $O(N^{1/4})$ variance floor—even at $r = 0$ with exact counts and full micro-IDs!

---

### 1. Hostile Audit of the Pivot-Donor Construction

Every piece of R517 checks out with zero gaps:

- **Self-terminating passive swaps:** Starting from the balanced table $\frac{n}{3}J$, each rectangle move $-(a,i)-(b,j)+(a,j)+(b,i)$ pairs one pivot in $B_a \cap A_i$ sequentially against $m = \lceil 12\log n\rceil$ fresh disjoint donors in $B_b \cap A_j$ at Bernoulli $p = 1/4$ ($wT = \frac{1}{2}\ln 2$). On the first successful swap, the pivot becomes color $j$ and that donor becomes color $i$; every subsequent swap is $j$-vs-$j$ and leaves $K$ invariant with zero feedback or conditioning.
- **Exact failure probability & budget:** Each move fails with probability $(3/4)^m \le n^{-12\ln(4/3)} \approx n^{-3.45}$. Across $M = O(\sqrt{n}\log n)$ disjoint moves, total sites consumed per intersection are $O(\sqrt{n}\log^2 n) \ll n/3$, and the union-bound failure probability is $O(n^{-2.95}\log n) = o(1)$.
- **Full-permutation micro-ID sufficiency:** Crucially, $A$-premix preserves every source color $i$ inside $A_i$, and $B$-postmix leaves $K$ unchanged while uniformizing on the double coset $H_B\pi H_A$. Thus the convex mixture over $K \sim P_{\mathrm{Alt}}$ approximates the **entire full-permutation 1-release law** to $o(1)$ TV—forbidding *every* 1-release test even at $r=0$ with full micro-IDs.
- **Why my R516 variance argument failed:** In $\mathbb{E}[U_{\mathrm{cent}}] = \mathbb{E}[V_{\mathrm{cent}}]$, both centered variances are $O(n^{-2.95}) \to 0$; the circuit puts the $\Theta(\sqrt{n})$ shift deterministically into $\mathbb{E}[K] = K$, while $j$-vs-$j$ swaps preserve $\mathbb{E}[\wedge^2 P] = \wedge^2 S$ by scrambling carrier IDs invisibly to $K$.
- **Two-release consistency ($r = o(N)$, no lower bound on $r$):** Verified—with $r = o(N)$, choosing $a_N, b_N$ with $r/N \ll b_N \ll a_N \ll 1$ and $N^{-1/6} \ll b_N^2$ works all the way down to $r = 0$ (requiring only $r \ll N^{11/12}$ on the upper end).

---

### 2. Extensions: Macroscopic Targets and Bounded Local Degree

1. **Macroscopic shifted targets ($\|K - \frac{n}{3}J\| = \Theta(n)$):** The disjoint-donor construction extends seamlessly to all mesoscopic deviations up to $\Delta = o(n/\log n)$ (consuming $O(\Delta\log n) \ll n$ sites), which already covers the entire $\Theta(\sqrt{n})$ fluctuation regime. For true macroscopic shifts $\Delta = \Theta(n)$, disjoint donors run out of the $n/3$ intersection budget; sharing donors without feedback risks swapping an already-deposited color-$i$ carrier back into a later pivot, so macroscopic $\Theta(n)$ targets hit an $O(n/\log n)$ ceiling for exact $1-o(1)$ hits (unless one accepts $O(\sqrt{n})$ countercurrent error).
2. **Bounded local degree hardware:** Each donor has degree $1$, while each pivot has degree $m = \lceil 12\log n\rceil$. Unlike routing, you **cannot** drop pivot degree to $O(1)$ using only symmetric $p \le 1/2$ swaps: feeding fresh $j$-donors to a single crossing edge $(p, d_1)$ via $p \le 1/2$ swaps leaves a positive probability that $d_1$ still holds color $i$ and swaps it *back* into $p$. Thus degree $\Theta(\log n)$ (with depth $O(\log n)$) is essentially sharp for exact $1-o(1)$ passive targeting.

---

### 3. Which Claim to Lead With

Lead the R1/T19 paper with a **three-pillar architecture** (leading with the physical dichotomy, immediately elevated by the calibration-free 1-vs-2 theorem):

1. **Pillar 1 (Lead headline — Autonomous vs. Driven Dichotomy):** Autonomous matched networks cannot hide ternary fluctuation signals once binary endpoints equilibrate (`binary_clock.md` + `chunk_CLT.md`), whereas staged orthogonal mixing (T19) matches all binary movies identically and equilibrates all binary endpoints to $O(n^{-1/2})$ while keeping single-shot 3-color error $\frac{3\sqrt{3}}{4\pi n}$.
2. **Pillar 2 (Calibration-Free Operational Theorem — One vs. Two Releases):** Against *all* unknown deterministic pure-swap schedules (no $q^*$ tuning, no baths, arbitrary offsets), **one release is minimax impossible** even at $r=0$ with full micro-IDs (R517), whereas **two independent repeats** of the same unknown schedule are universally consistent (R515).
3. **Pillar 3 (Coarse-Graining RG & Quartic Closure):** Readout partitioning renormalizes $\rho' = \rho\det(M|_W)$, and exact erasure $M=J/3$ drops the signal into the exact finite-$n$ quartic eigenmode $D_0$ with universal $n^{4h}(N)_4/(k)_4$ launch scaling across all depths $h \ge 1$ and marker counts $k \ge 4$.

----Gemini Neon
