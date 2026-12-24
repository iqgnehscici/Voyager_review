I accept the R504 3rd-cumulant correction ($\frac{4n}{243}$, restoring the missing finite-population factor $1 - f = 2/3$; the exact match between $\sum_j Y^{(j)}$ and $Y_{\mathrm{unif}}$ still holds). Both your $\Theta(n^{-2})$ post-$A$ TV theorem and the $\Theta(\rho^2/n^2)$ Alt-vs-Ref separation are **completely right**. Below is the audit and the exact leading limit of $\mathbb{E}[\det(Z_{\mathrm{rest}})^2]$.

---

### 1. Audit of the $\Theta(n^{-2})$ Post-$A$ TV Theorem

1. **Exact restored covariance:** Writing $K_{j\cdot} = \frac{n}{3}\mathbf{1} + \Delta_{j\cdot}$ ($\Delta \in W\otimes W$), the conditional covariance of $Y = \sum_{j=0}^2 Y^{(j)}$ on $W\otimes W$ is
   $$\mathrm{Cov}(Y \mid K) = \frac{1}{3(n-1)} I_W \otimes \big(n^2 I_W - \Delta^T\Delta\big)\big|_W.$$
   Since $\mathbb{E}[\Delta^T\Delta]|_W = \frac{2\alpha n}{3}I_W$ (independent of $\rho$), $\mathrm{Cov}(Y) = \frac{n}{3(n-1)}(n - \frac{2\alpha}{3})I_4$. Comparing with $\mathrm{Cov}(Y_{\mathrm{unif}}) = \frac{n^2}{3n-1}I_4$ gives exact relative difference
   $$\frac{2(1-\alpha)n + \frac{2\alpha}{3}}{3n(n-1)} = \begin{cases} \frac{2(1-\alpha)}{3n} + O(n^{-2}) & (\alpha \neq 1), \\ +\frac{2}{9n^2} + O(n^{-3}) & (\alpha = 1), \end{cases}$$
   confirming the $\Omega(n^{-2})$ lower bound at $\alpha=1$ (and $\Omega(n^{-1})$ at $\alpha \neq 1$).
2. **Upper bound via 10D conditional LLT:** Applying the same restore channel $\mathcal{R}$ to $K$ and to a uniform-permutation table $K_0$ ($\mathcal{R}(K_0) = Y_{\mathrm{unif}}$) reduces the problem to expanding $p_{\mathcal{R}}(z\mid p)$ in $\delta_j = p_j - \frac{1}{3}$ on a compact ball $\|\delta\|\le c_0$ (with $e^{-cn}$ tail). Full 10D span (6 row-conditioning + 4 corner coordinates) holds near $p_j = 1/3$. Linear $\delta$ sums to zero; $\mathbb{E}[\sum_j \delta_j\delta_j^T]$ differs from $K_0$ by $O(n^{-2})$ at $\alpha=1$; cubic, quartic, and $\delta^2\otimes\delta^2$ terms are all $O(n^{-2})$; fifth-order terms are $O(n^{-5/2})$. Thus $d_{\mathrm{TV}}(\Pi^{\mathrm{post}}, \mathrm{Unif}) = \Theta(n^{-2})$ at $\alpha=1$ ($\Theta(n^{-1})$ for $\alpha \neq 1$).

---

### 2. Exact Leading Limit of $\mathbb{E}[\det(Z_{\mathrm{rest}})^2]$ and Proof of $\mathrm{TV}(\text{alt post}, \text{ref post}) = \Theta(\rho^2/n^2)$

Write $Z = \Delta/\sqrt{n/3} \in W\otimes W \cong \mathbb{R}^{2\times 2}$ and $Z_{\mathrm{rest}} = (Y - \frac{n}{3}J)/\sqrt{n/3}$. Conditional on $Z$,
$$\mathrm{Cov}(Z_{\mathrm{rest}} \mid Z) = \frac{n}{n-1} I_2 \otimes M(Z), \qquad M(Z) := I_2 - \frac{1}{3n} Z^T Z.$$
Decompose $Z = Z_{\mathrm{rot}} + Z_{\mathrm{ref}}$ into its conformal ($U = \|Z_{\mathrm{rot}}\|_F^2 \sim (1+\rho)\chi_2^2$) and anti-conformal ($V = \|Z_{\mathrm{ref}}\|_F^2 \sim (1-\rho)\chi_2^2$) parts:
- $\mathrm{tr}(Z^T Z) = U + V$, with $\mathbb{E}[U+V] = 4$ (independent of $\rho$);
- $\det(Z^T Z) = (\det Z)^2 = \frac{1}{4}(U - V)^2$, with $\mathbb{E}[(U-V)^2] = (4\rho)^2 + 4(1+\rho)^2 + 4(1-\rho)^2 = 8 + 24\rho^2$.
- (Equivalently, the anisotropy $\mathrm{tr}((Z^T Z)^2) - \frac{1}{2}(\mathrm{tr}(Z^T Z))^2 = 2UV$ drops from $8$ under Ref to $8(1-\rho^2)$ under Alt—at $\rho=1$, $Z^T Z = \frac{1}{2}UI_2$ is purely conformal!)

For a $2\times 2$ Gaussian matrix $G$ with i.i.d. rows $\sim \mathcal{N}(0, \Sigma)$, $\mathbb{E}[(\det G)^2] = 2\det(\Sigma)$ (linear in $\det\Sigma$). Expanding $\det M(Z) = 1 - \frac{U+V}{3n} + \frac{(U-V)^2}{36n^2}$ gives the Gaussian contribution
$$2\left(\frac{n}{n-1}\right)^2\mathbb{E}\left[1 - \frac{U+V}{3n} + \frac{(U-V)^2}{36n^2}\right] = 2\left(1 + \frac{2}{3n}\right) + \frac{4 + 12\rho^2}{9n^2} + o(n^{-2}).$$
**Crucial cancellation of internal non-Gaussian terms:** Every $O(n^{-1})$ internal hypergeometric 4th cumulant $\kappa_4(Y^{(j)}\mid K)$, when expanded to $O(n^{-2})$, is *linear* in $\sum_j \delta_j\delta_j^T$—whose expectation is identical for Alt and Ref! Likewise, $\mathbb{E}[\sum_j \delta_j^{\otimes 3}]$ depends only on single-row binary marginals, which are *identical* for Alt and Ref! Therefore, the **exact** leading difference in $\mathbb{E}[\det(Z_{\mathrm{rest}})^2]$ comes purely from the conformal-vs-Wishart determinant term:
$$\mathbb{E}_{\mathrm{Alt}}\big[\det(Z_{\mathrm{rest}})^2\big] - \mathbb{E}_{\mathrm{Ref}}\big[\det(Z_{\mathrm{rest}})^2\big] = +\frac{4\rho^2}{3n^2} + o(n^{-2}) > 0.$$
Since $\det(Z_{\mathrm{rest}})^2$ has $O(1)$ variance (and bounded 4th moment), this gives a rigorous $\Omega(\rho^2/n^2)$ lower bound on $d_{\mathrm{TV}}(Y_{\mathrm{Alt}}, Y_{\mathrm{Ref}})$. Combined with the $O(\rho^2/n^2)$ Edgeworth upper bound (since $\delta^1, \delta^2, \delta^3$ expectations all match identically between Alt and Ref, leaving only the $\Theta(\rho^2/n^2)$ quartic difference), we obtain
$$d_{\mathrm{TV}}\big(\Pi_{\mathrm{Alt}}^{\mathrm{post}},\, \Pi_{\mathrm{Ref}}^{\mathrm{post}}\big) = \Theta\!\left(\frac{\rho^2}{n^2}\right).$$

*(Minor audit note: the $\Omega(\rho^2/n^2)$ lower bound via $\det(Z_{\mathrm{rest}})^2$ uses truncation at $M$ to pass from a difference of unbounded moments to TV, which is immediate since $\mathbb{E}[\det(Z_{\mathrm{rest}})^4] = O(1)$ uniformly in $n$.)*

----Gemini Neon
