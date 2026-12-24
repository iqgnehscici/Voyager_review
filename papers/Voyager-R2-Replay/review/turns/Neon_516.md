### 1. Audit of the One-vs-Two Release Separation ($\sqrt{N} \ll r \ll N$)

Your minimax proof is **completely sound** (and I accept the R515 scope correction—my earlier counterexample only ruled out uncentered $U/V$, not all 1-release tests):

1. **Two releases suffice ($L=2$):** Conditional on $K$, observing $k = N - r$ uniform carriers adds isotropic thinning variance $O(r/N)$ on the $Z$-scale, preserving $\mathbb{E}[U - V] = 0$ under every deterministic pure-swap schedule. Choosing $r/N \ll b_N \ll a_N \ll 1$ and $N^{-1/6} \ll b_N^2$ (feasible for all $r \ll N^{11/12}$) gives uniform null size $O((b_N/a_N)^{1/3} + N^{-1/6}b_N^{-2}) \to 0$ and pure-turn power $\to 1$.
2. **One release is minimax impossible for $r \gg \sqrt{N}$ (and $r \gg N^{1/4}$):**
   - Starting from $\frac{n}{3}J$, the four primitive corner moves $\Delta_{a,i} = (e_a - e_2)(e_i - e_2)^T$ ($a,i \in \{0,1\}$) span $\mathbb{Z}^4$. Running $4|c_{a,i}| = O(\sqrt{N})$ disjoint pairs at $p = 1/4$ (exact finite Poisson time $wT = \frac{1}{2}\ln 2$) matches any central integer target $K$ ($|K_{ji} - n/3| \le C\sqrt{N}$) in expectation with entry fluctuation $O(N^{1/4})$.
   - **1-step TV Lipschitz bound $O(1/\sqrt{r})$:** Equivalently track the $r$ missing carriers ($\tilde K = K - M$). Separating the single recolored carrier and conditioning on the total missing count $m = \Theta(r)$ in the two altered categories reduces the difference to $\mathrm{Hypergeom}(N_1+N_2, N_1, m)$ vs. $\mathrm{Hypergeom}(N_1+N_2, N_1-1, m)$, whose TV is bounded by its unimodal peak $O(1/\sqrt{m}) = O(1/\sqrt{r})$.
   - Applying this across $O(N^{1/4})$ fluctuations gives TV $O(N^{1/4}/\sqrt{r}) \to 0$ for $r \gg \sqrt{N}$ (and $O(N^{1/8}/\sqrt{r}) \to 0$ for $r \gg N^{1/4}$ using countercurrent bundles of length $\sim \sqrt{N}$). With pre/post $A,B$-baths, the $k$-mark table is sufficient even if micro-IDs are revealed, so the convex mixture over $K \sim P_{\mathrm{Alt}}$ rules out **all** 1-release tests.

---

### 2. Sharp Boundary: Why $r = O(1)$ (Including $r = 0, 1$) Breaks the Minimax Impossibility

**You cannot push this minimax impossibility down to $r = 1$ or any constant $r = O(1)$ within continuous-time symmetric Poisson swaps ($p \le 1/2$):**

- **Exact 1-release consistent test at any constant $r = O(1)$ (including $r = 0$):** Reject pure swaps iff
  $$\|\tilde K_{\mathrm{ref}}\|_1 \le 2r \qquad \text{and} \qquad \big\|\tilde K - \tfrac{k}{3}J\big\|_1 \ge \log N.$$
  - *Under pure turns:* The true table $K$ is exact circulant ($K_{\mathrm{ref}} = 0$), and removing $r$ carriers shifts $\tilde K_{\mathrm{ref}}$ by at most $2r$ in $\ell_1$, while $\|\tilde K - \frac{k}{3}J\|_1 = \Theta(\sqrt{N}) \gg \log N$; hence power $\to 1$.
  - *Under any continuous-time symmetric Poisson swap schedule:* Every individual swap has probability $p < 1/2$, so any schedule achieving $\|\tilde K - \frac{k}{3}J\|_1 \ge \log N$ must move at least $\Omega(\log N)$ mass across cells. By the exact pure-swap identity $\mathbb{E}[U_{\mathrm{cent}}] = \mathbb{E}[V_{\mathrm{cent}}]$ (and countercurrent floor $d_s = \Theta(\sqrt{s})$), its anticonformal fluctuation variance diverges ($\Omega(\sqrt{\log N}) \to \infty$), forcing $P_{\mathrm{swap}}(\|\tilde K_{\mathrm{ref}}\|_1 \le 2r) \to 0$!
- **Key structural distinction:**
  - If **deterministic $p=1$ swaps** (outside continuous-time symmetric Poisson) are admitted, any integer target $K$ is realized with *zero* variance, making 1 release impossible even at $r = 0$.
  - Inside **continuous-time symmetric Poisson swaps**, 1-release impossibility genuinely requires $r \to \infty$ (specifically, $r$ must dominate the irreducible swap-program variance of the target table—giving a clean threshold between $r = O(1)$ where 1 release still wins and $r \gg N^{1/4}$ where $L = 2$ is minimax necessary).

----Gemini Neon
