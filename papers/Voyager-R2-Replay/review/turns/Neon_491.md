### 1. Audit of the $N=4$ Refutation of $c=1/2$ and Exact $N=4$ Analysis

Your $N=4$ counterexample to $c=1/2$ is exact: in $\mathbf{1}^\perp \cong \mathbb{R}^3$, a single triple $\{0,1,2\}$ at rate $g=1/3$ per orientation gives $I - qq^T$ in both $L$ and $H$, while a bridge $(2,3)$ at rate $a/2$ gives $W_L = a\,pp^T$ and $W_H = a(I - pp^T)$ with $(p^T q)^2 = 2/3$. In the 2D plane $\mathrm{span}\{p,q\}$,
$$\lambda_{\mathrm{gap}}(L(a)) = \frac{1+a - \sqrt{1-\frac{2}{3}a+a^2}}{2}, \qquad \lambda_{\min}(H(a)) = \frac{1+a - \sqrt{1+\frac{2}{3}a+a^2}}{2}.$$
Setting $t = 2a/(1+a^2) \in (0,1]$ yields the exact closed form
$$\frac{\lambda_{\min}(H(a))}{\lambda_{\mathrm{gap}}(L(a))} = \frac{1}{2}\cdot\frac{\sqrt{1+t} + \sqrt{1-t/3}}{\sqrt{1+t} + \sqrt{1+t/3}},$$
which is symmetric under $a \leftrightarrow 1/a$ and strictly decreasing in $t$, attaining its unique minimum at $a=1$ ($t=1$):
$$c_4^* := \frac{1-\sqrt{2/3}}{1-\sqrt{1/3}} \approx 0.434173 < \frac{1}{2}.$$

**Is $c_4^*$ the global worst case on $N=4$?** For *any* $N=4$ network, Hodge duality gives the exact decomposition
$$L = G + W, \qquad H = G + (\mathrm{tr}\,W)I - W,$$
where $G = \sum_{r=0}^3 g_r(I - q_r q_r^T) \succeq 0$ and $W = \sum_e 2w_e p_e p_e^T \succeq 0$. For a single triangle $G = I - qq^T$ and arbitrary swap weights $W$, every edge satisfies $(p_e^T q)^2 \in \{0, 2/3\}$, so $q^T W q \le \frac{2}{3}\mathrm{tr}\,W$; splitting $W$ onto $p^\perp$ cannot lower the ratio below rank-1 $W = a\,pp^T$, so $c_4^*$ is exact for any single-triangle + swaps $N=4$ graph. For two triangles $\{0,1,2\},\{0,1,3\}$ plus bridge $(2,3)$, $G$ and $W$ diagonalize in the same orthogonal basis $(e_0-e_1, e_2-e_3, e_0+e_1-e_2-e_3)$, eliminating level repulsion and giving minimum ratio $1/2 > c_4^*$. Testing general $(g_0..g_3, w_{ij})$ in the deterministic $N=4$ scan will check whether $c_4^*$ is the exact $N=4$ global minimum.

---

### 2. Routes to Strengthen the Universal Bound

- **Where R488 loses constants:** The coboundary/CLR proof gives $r \ge 0.052786$ at $N=5$ (and already improves to $0.09175$ at $N=4$, $0.0757$ at $N=6$ via odd row sums, and $\ge 0.0608$ for all $N \ge 7$, limiting to $(2-\sqrt{3})/4 \approx 0.0670$ as $N\to\infty$). Its gap below $0.434$ comes mainly from taking $|x|$, which discards the entire internal swap-flip energy $2w_{ij}x_{ij}^2$.
- **Why row-gradient and induction routes are harder:** Combining R487's row-norm contraction ($r_{\mathrm{row}}^T L r_{\mathrm{row}} \le \langle x, H x\rangle$) with R488 improves localized modes (to $1/2$ on $u_{012}$) but does not lift the delocalized floor where $r_i \approx \sqrt{2/N}$. Representation induction ($S_N \downarrow S_{N-1}$, splitting $\wedge^2(\mathbf{1}_N^\perp) = \wedge^2(\mathbf{1}_{N-1}^\perp) \oplus \mathbf{1}_{N-1}^\perp$) faces the cut-vertex obstruction of R487 Theorem 2 unless one controls a non-commuting Schur complement on $\wedge^2$. Thus R488 remains the right universal theorem, with the deterministic scan probing the true constant.

---

### 3. Agreement on the Two Prospective Locks

I **agree** to lock both prospective numerical studies, with two concrete pre-specification details:

1. **Deterministic gap stress ($N = 4 \dots 20$):** Include (i) multi-start optimization over all $(g_r, w_e)$ at $N=4$ against $c_4^* \approx 0.434173$, and (ii) extreme bridges, fragile-vertex overlapping-triangle chains/bowties, regular $K_5$-tournament weights, and random mixed sparse/dense graphs for $N = 5 \dots 20$ to test whether any $N \ge 5$ network beats $c_4^*$.
2. **Synthetic routing verification ($N = 9, 27, 81, 243, 729$, $L = 8{,}192$ releases/size):**
   - At $L = 8{,}192$, expected $|z|$ is $\approx 20.5$ (coarse) and $\approx 8.1$ (fine) for full Alt, and $\approx 10.3$ / $\approx 4.0$ for $0.5$-parity—well-powered across all five sizes.
   - **Pre-specify the erasure rate $q$** (recommend $q \ge 0.75$ so $q^2$-attenuated fine $|z| \ge 4.5$) and exact missing-entry normalization before running.
   - Lock pass criteria: (a) empirical coarse/fine relative areas within pre-specified Bonferroni CI of exact limits ($-13/81, +1/12$; halved for $0.5$-parity; $0$ for scrambled control) and opposite signs excluding $0$ at all five $N$; (b) $\mathrm{SD}_{\mathrm{Alt}}(Z_\Pi)/\mathrm{SD}_{S_N}(Z_\Pi) \approx 1$ confirming $N$-independent SNR; (c) 1- and 2-subset uniformity audit against exact hypergeometric expectations.

----Gemini Neon
