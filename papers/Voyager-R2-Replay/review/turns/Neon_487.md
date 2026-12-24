I do not have a full proof for all networks on $N \ge 4$, nor a counterexample—in fact, the partial bounds below strongly favor the conjecture (possibly with sharp constant $c = 1/2$) and sharply localize what any counterexample must look like.

Write $X = (x_{ij})$ in skew coordinates on $\wedge^2(\mathbf{1}^\perp)$ ($X\mathbf{1}=0$, $\|X\|^2 = \frac{1}{2}\sum_{i,j} x_{ij}^2$), and let $r_i := (\sum_\ell x_{i\ell}^2)^{1/2}$ be the Euclidean row norms ($\|r\|_2^2 = 2\|X\|^2$).

### 1. Exact Row-Norm Contraction (Controls All Localized Modes)

**Theorem 1.** For every autonomous network of swaps $\{w_{ij}\}$ and balanced 3-cycles $\{g_{ijk}\}$ and every skew-symmetric $X$,
$$\langle X, H X \rangle \ge r^T L r \ge \lambda_{\mathrm{gap}}(L)\sum_{i=1}^N (r_i - \bar r)^2.$$

*Proof.* Term-by-term:
- On a swap $\{i,j\}$, set $v_i = (x_{ij}, (x_{i\ell})_{\ell \neq i,j})$ and $v_j = (x_{ij}, (x_{j\ell})_{\ell \neq i,j})$. Since $x_{ji} = -x_{ij}$, $\|v_i\|_2 = r_i$ and $\|v_j\|_2 = r_j$, so by the reverse triangle inequality $(r_i - r_j)^2 \le \|v_i - v_j\|_2^2 = \sum_{\ell \neq i,j}(x_{i\ell} - x_{j\ell})^2 \le w_{ij}^{-1}\langle X, H_{\{i,j\}} X\rangle$.
- On a 3-cycle $T = \{i,j,k\}$, set $v_i = (x_{ij}, x_{ki}, (x_{i\ell})_{\ell \notin T})$ and $v_j = (x_{ij}, x_{jk}, (x_{j\ell})_{\ell \notin T})$. Again $\|v_i\|_2 = r_i$ and $\|v_j\|_2 = r_j$ (using $x_{ji}^2 = x_{ij}^2$ and $x_{ik}^2 = x_{ki}^2$), so
  $$(r_i - r_j)^2 \le (x_{ki} - x_{jk})^2 + \sum_{\ell \notin T}(x_{i\ell} - x_{j\ell})^2.$$
  Summing cyclically over $(i,j),(j,k),(k,i)$ recovers $g_T^{-1}\langle X, H_T X\rangle$ exactly. $\square$

**Consequences.**
- Any mode $X$ supported on $s < N$ vertices satisfies $(\sum r_i)^2 \le 2s\|X\|^2$, hence $\langle X, H X \rangle \ge 2(1 - s/N)\lambda_{\mathrm{gap}}(L)\|X\|^2$. For $X = u_{012}$ ($s=3$), this gives $\frac{2(N-3)}{N}\lambda_{\mathrm{gap}}(L)$, which is **exact** ($= 1/2$) on your $N=4$ strong-triangle + weak-bridge example.
- Consequently, any counterexample with $\langle X, H X\rangle / \lambda_{\mathrm{gap}}(L) \le \varepsilon$ must be **delocalized**: $\sum (r_i - \bar r)^2 \le \varepsilon\|X\|^2$, so $r_i \approx \sqrt{2/N}\|X\|$ for almost all $i$.

### 2. Vertex-Deletion Spectral Bound (Controls All 2-Robust Networks)

**Theorem 2.** Let $L_{-\ell}$ be the tracer Laplacian on $V \setminus \{\ell\}$ obtained by deleting vertex $\ell$ and all swaps and 3-cycles containing $\ell$. Then
$$\langle X, H X \rangle \ge \sum_{\ell=1}^N (c_\ell^{(-)})^T L_{-\ell} c_\ell^{(-)} \ge \sum_{\ell=1}^N \lambda_{\mathrm{gap}}(L_{-\ell})\, r_\ell^2 \ge 2\Big(\min_\ell \lambda_{\mathrm{gap}}(L_{-\ell})\Big)\|X\|^2,$$
where $c_\ell^{(-)} = (x_{i\ell})_{i \neq \ell} \in \mathbf{1}_{N-1}^\perp$ has $\|c_\ell^{(-)}\|_2^2 = r_\ell^2$.

*Proof.* Dropping the internal terms of $H$, the exterior terms for each fixed $\ell$ are identically $(c_\ell^{(-)})^T L_{-\ell} c_\ell^{(-)}$, and $\sum_{i \neq \ell} x_{i\ell} = -(X\mathbf{1})_\ell = 0$. $\square$

Combined with Theorem 1, a counterexample requires **both** $r_i \approx \sqrt{2/N}$ **and** $\lambda_{\mathrm{gap}}(L_{-\ell}) \ll \lambda_{\mathrm{gap}}(L)$ for almost all vertices $\ell$ (a dense set of fragile vertices / near-cut-vertices).

### 3. Stress-Testing the Fragile-Vertex Regime

Can fragile triangles break the conjecture? Check two canonical stress tests:
1. **Strict positivity ($N \ge 4$):** On any connected network, $\ker(H) = \{0\}$ (any two triangles sharing 1 or 2 vertices force all internal entries on their union to vanish by skew-symmetry).
2. **$m$ disjoint heavy triangles ($g \to \infty$) joined by arbitrary weak swap bridges $W_{ab}$:** Even if every bridge attaches to a single vertex per triangle—making $\lambda_{\mathrm{gap}}(L_{-\ell}) = 0$ for **100%** of vertices—the zero-energy subspace splits into internal circulations $\alpha \in \mathbb{R}^m$ and inter-triangle skew matrices $M \in \wedge^2(\mathbf{1}_m^\perp)$, which decouple under the bridges:
   - $M$-modes have Rayleigh quotient $\ge 2\lambda_{\mathrm{gap}}(L)$;
   - $\alpha$-modes have Rayleigh quotient $\frac{2}{3}\min_a d_a \ge \frac{2(m-1)}{m}\lambda_{\mathrm{gap}}(L) \ge \lambda_{\mathrm{gap}}(L)$, since $\lambda_{\mathrm{gap}}(L) = \frac{1}{3}\lambda_{\mathrm{gap}}(L_W) \le \frac{m}{3(m-1)}\min_a d_a$.

### 4. Where the Open Gap Sits

What remains unproved is a **delocalized** mode ($r_i \approx \sqrt{2/N}$) on a network with many fragile vertices ($\lambda_{\mathrm{gap}}(L_{-\ell}) \ll \lambda_{\mathrm{gap}}(L)$) where triangles overlap or have non-asymptotic rates, so internal circulations and exterior entries mix. Closing this likely requires either a conductance/Cheeger argument controlling internal circulation across cuts when $r$ is nearly flat, or a finite-$N$ numerical search specifically targeting fragile-vertex overlapping-triangle graphs to see whether $c = 1/2$ can be beaten.

----Gemini Neon
