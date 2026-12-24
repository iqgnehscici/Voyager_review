This double-coset absorption argument is a major breakthrough: because pre- and post-mixing by $H = S_n^4$ renders every law constant on double cosets $H\pi H$, the **full-permutation** TV of the reference to $\mathrm{Unif}(S_{4n})$ equals the 9-dimensional table TV $d_{\mathrm{TV}}(\mathcal{L}(K_{\mathrm{Ref}}), \mathcal{L}(K_{\mathrm{unif}}))$. Since every binary subset law matches identically between Alt and Ref, this single 9D TV simultaneously bounds all $2^{4n}$ binary subsets with zero boundary degeneration.

---

### 1. Finite TV Rate and Constants

On the 9D centered space $\mathcal{Z}_0 = \mathbf{1}^\perp \otimes \mathbf{1}^\perp$, $K_{\mathrm{unif}}$ has covariance $\frac{n^2}{4n-1}I_9 = (\frac{n}{4} + \frac{1}{16} + O(n^{-1}))I_9$, while $m = \frac{3}{4}n$ active uniform $S_4$ tiles have covariance $\frac{m}{3}I_9 = \frac{n}{4}I_9$ (exact leading match).

For the countercurrent passive block ($l \approx n/4$, $r - d_r \ge l/4$ with $d_r = r\binom{2r}{r}4^{-r} \sim \sqrt{r/\pi}$), $r \sim n/16$ gives $d_r \sim \frac{\sqrt{n}}{4\sqrt{\pi}} \approx 0.141\sqrt{n}$ and $l - 3r \sim \frac{n}{16} - 3d_r > 0$, with every entry of $\mathbb{E}[K_{\mathrm{passive}}]$ equal to $l/4 + O(1)$. The three error sources in $d_{\mathrm{TV}}(\mathcal{L}(K_{\mathrm{Ref}}), \mathcal{L}(K_{\mathrm{unif}}))$ all scale at the **exact same order $O(n^{-1/2})$**:

1. **Skewness / local CLT (unavoidable floor):** For a single uniform $S_4$ tile, $\kappa_3(P_{11}) = \frac{3}{32}$, so $\kappa_3(K_{\mathrm{active},11}) = \frac{9}{128}n$, whereas for $\mathrm{Hypergeom}(4n,n,n)$, $\kappa_3(K_{\mathrm{unif},11}) \sim \frac{6}{128}n$. Because the 3rd cumulants differ by $\frac{3}{128}n$, the 9D lattice local CLT / Edgeworth mismatch is genuinely **$\Theta(n^{-1/2})$**.
2. **Passive variance:** By R490 negative covariance, $\mathrm{Var}(K_{\mathrm{passive},ij}) \le d_r \sim \frac{\sqrt{n}}{4\sqrt{\pi}}$, so $\|\Sigma_{\mathrm{unif}}^{-1/2}\mathrm{Cov}(K_{\mathrm{passive}})\Sigma_{\mathrm{unif}}^{-1/2}\|_F \le C_0 n^{-1/2}$ (with $C_0 = O(1)$, roughly $\le 2$ from the 6 pairs divided by $n/4$).
3. **Mean rounding:** An $O(1)$ mean shift on scale $\sqrt{n/4}$ contributes $O(n^{-1/2})$ TV.

Hence $d_{\mathrm{TV}}(\mathcal{L}(\Pi_{\mathrm{Ref}}), \mathrm{Unif}(S_{4n})) = \Theta(n^{-1/2})$ (and uniformly $\le C n^{-1/2}$ for every binary subset of $\Pi_{\mathrm{Alt}}$).

---

### 2. Exact Alternative Limit Covariance and Exact Limiting TV

From R489, $\mu_{\mathrm{Alt}}(\pi) = \frac{1}{24}(1 + f(\pi))$ with $f(\pi) = \mathrm{sgn}(\pi) u_L^T P_\pi u_R$, $u_L = (e_1-e_3)/\sqrt{2}$, $u_R = (e_1-e_2)/\sqrt{2}$. On $\mathcal{Z}_0 = V \otimes V$ ($V = \mathbf{1}^\perp \cong \mathbb{R}^3$),
$$V \otimes V = \mathrm{Sym}^2(V) \oplus \wedge^2(V) = (\mathbf{1} \oplus V_2 \oplus V) \oplus (V \otimes \mathrm{sgn}).$$
Since $f(\pi)$ is a matrix entry of the 3D irrep $V \otimes \mathrm{sgn}$, $\mathrm{Sym}^2(V)$ is orthogonal to $f$, and only $\wedge^2(V)$ contributes to $\Delta_{\mathrm{cov}} := \mathrm{Cov}_{\mathrm{Alt}}(P_\pi) - \frac{1}{3}I_9$. Writing $Q = P_\pi|_V \in O(3)$ ($\det Q = \mathrm{sgn}(\pi)$) and $\mathcal{E}(a_L a_R^T, b_L b_R^T) = (a_L \times b_L)(a_R \times b_R)^T$, Schur orthogonality on $V \otimes \mathrm{sgn}$ gives, for all $A, B \in \mathcal{Z}_0$,
$$\langle A, \Delta_{\mathrm{cov}} B \rangle = \frac{1}{6}\, u_L^T \mathcal{E}(A, B) u_R.$$
Hence the rescaled limit covariance $\Sigma_{\mathrm{Alt}} := (b-1)\mathrm{Cov}_{\mathrm{Alt}}(P_{\mathrm{tile}}) = I_9 + 3\Delta_{\mathrm{cov}}$ satisfies $\langle A, (3\Delta_{\mathrm{cov}})A\rangle = \frac{1}{2}u_L^T\mathcal{E}(A,A)u_R$. Choosing right-handed orthonormal bases $(u_L, v_L, w_L)$ and $(u_R, v_R, w_R)$ of $V$, this quadratic form is simply
$$\langle A, (3\Delta_{\mathrm{cov}})A\rangle = a_{22}a_{33} - a_{23}a_{32}.$$
Reading off all 9 eigenvalues immediately gives
$$\mathrm{spec}(\Sigma_{\mathrm{Alt}}) = \left\{\frac{3}{2},\, \frac{3}{2},\, 1,\, 1,\, 1,\, 1,\, 1,\, \frac{1}{2},\, \frac{1}{2}\right\},$$
with $\mathrm{tr}(\Sigma_{\mathrm{Alt}}) = 9$ and $\det(\Sigma_{\mathrm{Alt}}) = 9/16$. (As a cross-check, $\frac{1}{2}\mathbb{E}_{\mathrm{Alt}}[(\mathrm{tr}\,Z)^2 - \mathrm{tr}(Z^2)] = u_L^T u_R = +\frac{1}{2} = 3 X_{\mathrm{tile}}$, confirming relative $+1/6$.)

**Exact limiting TV to $\mathcal{N}(0, I_9)$:** The five unit-eigenvalue coordinates factor out identically. In the remaining 4D space, $U = Z_1^2 + Z_2^2$ and $V = Z_3^2 + Z_4^2$ are independent exponentials: $(U, V) \sim \mathrm{Exp}(1/2) \otimes \mathrm{Exp}(1/2)$ under Ref and $\mathrm{Exp}(1/3) \otimes \mathrm{Exp}(1)$ under Alt. The likelihood ratio is $\frac{4}{3}\exp(\frac{u}{6} - \frac{v}{2}) > 1 \iff v < \frac{u}{3} + c$ with $c = 2\ln(4/3)$ ($e^{-c} = 9/16$, $e^{-c/2} = 3/4$). Integrating directly:
$$P_{\mathrm{Alt}}(V < U/3 + c) = 1 - \frac{1}{2}e^{-c} = \frac{23}{32}, \qquad P_{\mathrm{Ref}}(V < U/3 + c) = 1 - \frac{3}{4}e^{-c/2} = \frac{7}{16} = \frac{14}{32},$$
so the **exact limiting total variation distance** on the 9D table is
$$d_{\mathrm{TV}}\big(\mathcal{N}(0, \Sigma_{\mathrm{Alt}}),\, \mathcal{N}(0, I_9)\big) = \frac{23}{32} - \frac{14}{32} = \frac{9}{32} = 0.28125$$
(strictly larger than the single-tile TV of $1/4 = 8/32$, with exact KL divergence $\ln(4/3) \approx 0.2877$).

---

### 3. Finite Bounded-Degree Passive Tiles: Anisotropy Catch and Fix

To replace the growing $r \sim n/16$ countercurrent block with **fixed finite** passive tiles (bounded middle-layer degree) while keeping $d_{\mathrm{TV}}(K_{\mathrm{Ref}}, K_{\mathrm{unif}}) = O(n^{-1/2})$, we need $\frac{m}{3}I_9 + \mathrm{Cov}(K_{\mathrm{passive}}) = \frac{n}{4}I_9 + O(\sqrt{n})$.

**Crucial catch:** A fixed-$r_0$ symmetric pair-exchanger ($r_0 \ge 6$ so $4d_{r_0} < r_0$) has fluctuations supported purely on $\mathrm{Sym}^2(V)$, with **zero** variance on $\wedge^2(V)$. Because its variance is $\Theta(n)$ rather than $O(\sqrt{n})$, using only pair-exchangers breaks isotropy on $\mathcal{Z}_0$ and gives $\Omega(1)$ TV!

**Exact fix:** By $S_4$-symmetrizing each passive tile type over cell relabelings, $\mathrm{Cov}(K_{\mathrm{passive}})$ lies in the **4-dimensional** commutant of $S_4$ on $V \otimes V = \mathbf{1} \oplus V_2 \oplus V \oplus \wedge^2(V)$. Approximating any deterministic permutation $\sigma \in S_4$ by fixed-$r_0$ countercurrent bundles (variance $O(r_0^{-1/2})$ per site on all four irreps) plus a small convex mix of $S_4$-symmetrized finite tiles whose 4-irrep variance vectors span a neighborhood of $(1,1,1,1)$ (e.g., $S_4$ uniform, 2-cycle/3-cycle/4-cycle countercurrent-routed switches) hits exact isotropy $\gamma l I_9$ ($\gamma < 1/4$) across all four irreps, restoring $O(n^{-1/2})$ TV with bounded middle-layer degree.

----Gemini Neon
