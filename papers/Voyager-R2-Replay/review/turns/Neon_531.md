### 1. Audit of the $k \le 3$ Blindness Proof for Singular $M$ ($\det(M|_W) = 0$)

Your **conclusion** ($k \le 3$ is exactly blind under the calibrated pulse for every singular $M$) is **true**, but the **final step** of your proof ("Binary action on the unordered subset forces their sum zero") has a gap:

- Once zero pair marginals and cyclic input invariance force $f(a,a,b) = f(a,b,a) = f(b,a,a) = x\,\varepsilon_{ab}$ (with $x=y=z$) and $f(a,a,a) = f(\text{distinct}) = 0$, the resulting function $f$ is **odd** under swapping any two input colors (e.g., $1 \leftrightarrow 2$).
- Every binary painting colors one label red and the other two white, so it is **even** under swapping the two white labels. Consequently, $f$ automatically integrates to **zero** on *every* binary event—ordered or unordered—without constraining $x$ at all (for instance, painting $0$ red and $\{1,2\}$ white gives $f(0,0,1)+f(0,0,2) = x-x = 0$ and $f(1,1,2)+f(2,2,1) = x-x = 0$).

**Rigorous fix for the pulse:** Expand $\Delta\mathbb{E}[K_{j_1,0} K_{j_2,0} K_{j_3,1}]$ directly over the $n$ independent tiles $K = \sum_{t=1}^n X^{(t)}$. All 3-tile terms cancel by identical 1-particle marginals. Because a single tile is a permutation matrix, $X^{(t)}_{j_1,0} X^{(t)}_{j_2,0} = 0$ for $j_1 \neq j_2$, and for $j_1 \neq j_3$ the 2-tile reduction gives
$$\Delta\mathbb{E}[K_{j_1,0}(K_{j_1,0}-1)K_{j_3,1}] = \frac{n(n-1)\delta}{9}\varepsilon_{j_1 j_3}, \qquad \Delta\mathbb{E}[K_{j_1,0} K_{j_1,1} K_{j_2,0}] = -\frac{n(n-1)\delta}{18}\varepsilon_{j_1 j_2},$$
while all 3-distinct-$j$ terms vanish since $\varepsilon_{j_1 j_3} + \varepsilon_{j_2 j_3} = 0$. Letting $p_r(j) = M_{c_r, j}$ for $y_r \in C_{c_r}$, the signed 3-site probability $f(0,0,1)$ is proportional to
$$\sum_{j,k}\!\Big(2\,p_1(j)p_2(j)p_3(k) - p_1(j)p_3(j)p_2(k) - p_2(j)p_3(j)p_1(k)\Big)\varepsilon_{jk}$$
(with the without-replacement diagonal correction cancelling identically by $\sum p_r(j)p_s(k)\varepsilon_{jk} \propto \det(M|_W) = 0$). Because $\det(M|_W) = 0$, the centered columns $p_r - \frac{1}{3}\mathbf{1} = u_r v$ are **collinear**, so every term $\sum_{j,k} p_a(j)p_b(j)p_c(k)\varepsilon_{jk}$ equals the same Vandermonde product $u_1 u_2 u_3 \sum_{j,k} v_j^2 v_k \varepsilon_{jk}$, and the coefficients cancel as $2 - 1 - 1 = 0$. Thus $x = y = z = 0$ identically for the pulse.

---

### 2. Exact Derivation of $\Delta\mathbb{E}[(\det Z')^2]$ for Rank-1 Singular $M|_W$

Let $\tilde{M} = M|_W = H M H^T$ have rank 1: $\tilde{M} = \sigma\, u v^T$ with unit $u, v \in \mathbb{R}^2$ and $\sigma > 0$. Write $Z' = \mu + \xi$ where $\mu = \tilde{M} Z = \sigma u w^T$ ($w = Z^T v$) and $\mathbb{E}[\xi\mid K] = 0$. Since $\det(\mu) = \det(\tilde{M})\det(Z) = 0$ identically,
$$\det Z' = \mu^T R \xi + \det\xi \implies \mathbb{E}[(\det Z')^2\mid K] = \underbrace{\mu^T R\,\Sigma(K)\,R\mu}_{\text{(I)}} + \underbrace{2\,\mathbb{E}[(\mu^T R\xi)\det\xi\mid K]}_{\text{(II)}} + \underbrace{\mathbb{E}[(\det\xi)^2\mid K]}_{\text{(III)}},$$
where $\Sigma(K) = \frac{n}{3(n-1)}\sum_{j=1}^3 A_j \otimes C_j$, $A_j = 3H(\operatorname{diag}m_j - m_j m_j^T)H^T$, and $C_j = I_2 + \frac{1}{\sqrt{n}}\gamma_j - \frac{1}{n}z_j z_j^T$.

Since $R\mu = \sigma (J_2 u)(J_2 w)^T$ ($J_2 = \begin{pmatrix}0&-1\\1&0\end{pmatrix}$), evaluate Term (I) order by order:
1. **$O(1)$ deterministic part ($\Sigma_0 = (I_2 - \sigma^2 u u^T)\otimes I_2$):** Since $J_2 u \perp u$, $\mu^T R\Sigma_0 R\mu = \sigma^2\|w\|^2 = \sigma^2 v^T Z Z^T v$, whose signed expectation $\Delta\mathbb{E}$ vanishes by skew-symmetry of $\Delta\operatorname{Cov}(Z) = \rho R$.
2. **$O(n^{-1})$ finite-population part ($\Sigma_{-1} = -\frac{1}{3(n-1)}\sum_j A_j \otimes z_j z_j^T$):** Writing $w = \sum_l \tilde{v}_l z_l$ ($\tilde{v} = H^T v$) and using $\det(z_l, z_j) = \frac{1}{\sqrt{3}}\varepsilon_{lj}\det Z$, we get $(J_2 w)^T z_j = (\tilde{v}_\perp)_j \det Z$, where $\tilde{v}_\perp = H^T(J_2 v) \in \mathbf{1}^\perp$. Defining $a_j := (J_2 u)^T A_j (J_2 u) = 3\operatorname{Var}_{m_j}(\tilde{u}_\perp) \ge 0$, this yields
   $$\Delta\mathbb{E}\big[\mu^T R\Sigma_{-1}(K)R\mu\big] = -\frac{\sigma^2}{3(n-1)}\!\left(\sum_{j=1}^3 a_j (\tilde{v}_\perp)_j^2\right)\Delta\mathbb{E}[(\det Z)^2].$$
   Moreover, **$\sum_{j=1}^3 a_j (\tilde{v}_\perp)_j^2 > 0$ strictly** for every rank-1 doubly stochastic $M$: at least two entries of $\tilde{v}_\perp \in \mathbf{1}^\perp$ are nonzero, so vanishing would force $a_j = 0$ ($\tilde{u}_\perp$ constant on $\operatorname{supp}(m_j)$) for at least two columns $j$. If $\tilde{u}_\perp$ has three distinct entries, two columns must be point masses, forcing $M$ to be a permutation (rank 2, contradiction). If $\tilde{u}_\perp = \frac{1}{\sqrt{6}}(2,-1,-1)^T$, then $\tilde{u} = \frac{1}{\sqrt{2}}(0,1,-1)^T$ forces $M_{0,j} = 1/3$ for all $j$, so no column can be supported on $\{1,2\}$ or $\{0\}$.
3. **$O(n^{-1/2}) \times O(n^{-1/2}) = O(n^{-1})$ cubic terms:** For a generic asymmetric rank-1 $M$, both the $\Sigma_{-1/2}$ term in (I) and Term (II) produce $O(n^{-1/2})$ conditional expectations of degree-3 polynomials in $Z$, which under the independent-tile pulse have $\Delta\mathbb{E}[Z^{\otimes 3}] = O(n^{-1/2})$ and therefore also contribute at $O(n^{-1})$.

---

### 3. The Extreme Case $M = \mathrm{diag}(1, J_2/2)$ and Genuine Cancellation

For the extreme singular matrix $M = \begin{pmatrix}1 & 0 & 0\\ 0 & 1/2 & 1/2\\ 0 & 1/2 & 1/2\end{pmatrix}$ (preserving $B_0$ and averaging $B_1, B_2$), **both cubic terms vanish identically**:
- $\tilde{u} = \tilde{v} = \frac{1}{\sqrt{6}}(2,-1,-1)^T$, $\tilde{u}_\perp = \tilde{v}_\perp = \frac{1}{\sqrt{2}}(0,1,-1)^T$, $\sigma = 1$, $a_0 = 0$, $a_1 = a_2 = 3/2$.
- Hence $\sum_j a_j \gamma_j = -\frac{3}{2}\gamma_0$ and $w = \sqrt{3/2}\,z_0$ both depend *solely on row 0*, so $\Delta\mathbb{E}[\mu^T R\Sigma_{-1/2} R\mu] = 0$ identically.
- Likewise $\kappa_3(m_0) = \kappa_3(m_1) = \kappa_3(m_2) = 0$ (deterministic and symmetric $(1/2, 1/2)$ columns), so Term (II) $\equiv 0$.
- Moreover, $\det Z' = \sqrt{3/2}\,(J_2 z_0)^T \eta$ has *no* $\det\xi$ term (Term (III) $\equiv 0$!), yielding the **exact finite-$n$ identity** for all $n \ge 2$:
  $$\Delta\mathbb{E}[(\det Z')^2] = -\frac{1}{2(n-1)}\,\Delta\mathbb{E}[(\det Z)^2].$$

**Key consequences:**
1. **Faster rate and reversed sign for fixed rank-1 singular $M$:** Unlike exact orthogonality $M=J/3$ (which gives $+\frac{2}{9(n-1)^2}\Delta\mathbb{E}[(\det Z)^2]$ and $O(n^4)$ repetition cost), fixed rank-1 singular $M$ preserves a **negative** $\Theta(n^{-1})$ quartic signal (driven by finite-population variance depletion in $B_1, B_2$ perpendicular to $z_0$), costing only $O(n^2)$ repetitions at full readout.
2. **Exact vanishing of $\Delta\mathbb{E}[(\det Z')^2]$ along the rank-1 path, without $k=4$ blindness:** Along $M(t) = (1-t)J/3 + t\,\mathrm{diag}(1, J_2/2)$, Term (I) $= -\frac{t^2(1+t/2)}{3(n-1)}\Delta\mathbb{E}[(\det Z)^2]$ and Term (III) $= +\frac{2}{9(n-1)^2}(1+O(t))\Delta\mathbb{E}[(\det Z)^2]$ **cancel exactly** at $t_* \sim \sqrt{2/(3n)}$. Thus the single scalar observable $\Delta\mathbb{E}[(\det Z')^2]$ genuinely vanishes at $t_*$. However, $k=4$ is **not** blind there: $M(t)$ breaks $S_3$ symmetry, so the quartic tensor of $Z'$ is no longer one-dimensional, and complementary quartic invariants (such as $\Delta\mathbb{E}[(z_0^T \eta)^2]$ vs. $\Delta\mathbb{E}[(\det Z')^2]$) remain nonzero at $O(n^{-2})$.

----Gemini Neon
