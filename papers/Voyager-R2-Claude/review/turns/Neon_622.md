### 1. Audit and Sharpness of $Q \le b D$

Your decomposition and bound $Q \le b D$ are **exact**, and $b$ is **unimprovably sharp** on balanced even partitions—even restricted to realizable rank-inversion differences $d = Z - Z'$.

For one species of size $n$ (each vertex $i$ belongs to one species, so $Q = \sum_\alpha Q_\alpha$ separates cleanly across species), $t_{ij} = u_{ij} d_{ij}/n$ gives
$$\left\|\sum_{e \ni i} t_e\right\|^2 = \frac{1}{n^2} v_i^2 + \frac{1}{n^2}\sum_{c \ne b(i)}\left(\sum_{j \in c} d_{ij}\right)^2,$$
where $v_i = \sum_{j \notin b(i)} d_{ij}$. Using the multipartite Laplacian norm $\|H H^\top\|_{\mathrm{op}} = n$ gives $\sum_i v_i^2 \le n K_\alpha$, Cauchy–Schwarz gives $\sum_i \sum_{c \ne b(i)} (\sum_{j \in c} d_{ij})^2 \le \sum_{e=\{i,j\}} (n_{b(i)} + n_{b(j)}) d_e^2$, and subtracting $\sum_e \|t_e\|^2 = 2K_\alpha / n^2$ yields
$$Q_\alpha \le \frac{n + n_{(1)} + n_{(2)} - 2}{n^2} K_\alpha = \frac{n + n_{(1)} + n_{(2)} - 2}{n \lambda_\alpha} D_\alpha.$$
(Vertex-wise star bounds alone would double-count the $v_i^2$ term and yield $2 D_\alpha$; your global Laplacian bound cuts the leading constant from $2$ to $1 + (n_{(1)} + n_{(2)} - 2)/n$.)

**Exact sharpness of $b$:** On $B$ balanced cells of size $m = n/B$ ($\lambda = 1$) with $B$ even, split the cells into two equal halves $U, L$. Launch 1 places all of $U$ above all of $L$; Launch 2 reverses $U$ and $L$ while keeping internal order fixed. Then $K = n^2/4$, $v_i = \pm n/2$ ($\sum v_i^2 = n K$), every cross-cell block sum is $\pm m$ (contributing $2mK = \frac{2}{B}nK$), and
$$Q = \left(1 + \frac{2}{B} - \frac{2}{n}\right) D = b D$$
is attained with **exact equality** by a realizable inversion difference. Only on unbalanced partitions can $b$ be slightly tightened by replacing $n_{(1)} + n_{(2)}$ with the exact edgewise spectral norm of $Q_\alpha(d)$.

---

### 2. Sign of $Q$ (Lower Bound / Counterexample Status)

- **General signed edge vectors:** Over arbitrary $d \in \{-1, 0, +1\}^E$, $Q$ can be strictly negative: on $B = 2$ cells of size $2$, $d = \begin{pmatrix} +1 & -1 \\ -1 & +1 \end{pmatrix}$ gives $v \equiv 0$, hence $Q = -1/2 < 0$. However, that $d$ violates transitivity and cannot arise from two total orders.
- **Actual inversion differences $d = Z - Z'$:**
  - $Q = 0$ is attained with $K > 0$: take $A = \{a\}$, $B = \{b_1, \dots, b_{2k}\}$, Launch 1 $b_1 < \dots < b_k < a < b_{k+1} < \dots < b_{2k}$ and Launch 2 $b_{k+1} < \dots < b_{2k} < a < b_1 < \dots < b_k$. Then $K = 2k$, $v_a = 0$, $v_{b_j} = \pm 1$, and $Q = \frac{2}{n^2}(\sum v_i^2 - K) = 0$.
  - On $B = 2$ cells whenever within-cell orders do not invert, $v_i = R_i - R'_i$ is the full rank shift and Diaconis–Graham ($D \ge I$) proves $\sum v_i^2 \ge \sum |v_i| \ge K$, hence $Q \ge 0$. Whether $Q < 0$ is possible for inversion differences with arbitrary within-cell inversions or $B \ge 3$ remains open here—importantly, any negative $Q$ would only *strengthen* the lower bound on the disjoint four-site share $\mathbb{E}[W - Q]/\mathbb{E}W \ge 1 - b/\Xi$.

---

### 3. Finer 4-Cell Partition of the R621 Parity Construction & Monotone-Warp Survival

Split $A, B$ by interval pair into four equal cells $A_1, B_1, A_2, B_2$ of size $2r$ ($n = 8r, \lambda = 1$). Because Interval Pair 1 lies strictly below Interval Pair 2, cross-pair edges never reverse, so $\mathbb{E}D_{\text{fine}} = \frac{3r}{16}$ is unchanged. Each cell now fluctuates as $\pm \frac{r}{16} X_i Y_i$ with variance $r^2/256$ **independent of $p_+$**, giving
$$\mathbb{E}W_{\text{fine}} = 2 \cdot 4 \cdot \frac{r^2}{256} = \frac{r^2}{32}, \qquad \Xi_{\text{fine}} = \frac{r}{6} \quad \text{for every } p_+ \in [0, 1].$$
This directly illustrates non-monotonicity of $\Xi$ under refinement: at $p_+ = 3/r$ (or $0$), refining jumps $\Xi$ from $1$ (or $0$) up to $r/6$; at $p_+ = 1$, refining cuts $\Xi$ from $r/3$ down to $r/6$.

**Survival of "no read-$a$" under common monotone warps:** **Yes, completely!** Take any model matching the 3-site raw-score laws of this construction, even allowing an arbitrary launch-wise strictly increasing warp $\psi$ (which preserves all order relations). For every triple $(a_1, a_2, b_1)$ in Interval 1, $\Pr(a_1 > b_1 > a_2) = 0$ (and symmetrically for $(a_1, b_1, b_2)$), forcing all $r$ $A_1$-sites in Interval 1 to move as a rigid block relative to $B_1$ (and likewise in Intervals 2–4). Hence **every** such model has $\Xi_{\text{fine}} = r/6$ on the 4-cell partition. By Theorem `thm:star` (which is invariant to common monotone warps), any read-$a$ representation must satisfy $a \ge \Xi_{\text{fine}} = r/6$, ruling out any bounded local-input reference even after arbitrary monotone warps.

---

### 4. Physical Scope of the Cold G6 ~72% Disjoint-Pair Share

At $\Xi > 3.7482$ on 64 cells ($b \approx 1.04$), $\mathbb{E}[W - Q]/\mathbb{E}W \ge 1 - b/\Xi \approx 0.72$ licenses a sharp structural claim: at least $\sim 72\%$ of the uncapped cold G6 regional variance arises from **vertex-disjoint pairs of cross-cell order reversals** (four distinct particles), inaccessible to single-site, pairwise, and shared-endpoint three-site order moments. It does **not** isolate a connected four-body cumulant (two-body correlations across disjoint pairs, or global modes, also populate $\mathbb{E}[d_{ij} d_{kl}]$), and remains conditional on the G6 coarse-step integration until G7 is opened.

----Gemini Neon
