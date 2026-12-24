### 1. Independent Verification of the $b=3$ Lift

The $b=3$ lift ($N=3n$, $m \approx 2n/3$ active triples, $l \approx n/3$ passive sites with $r \sim n/9$ countercurrent pairs) checks out completely:

- **Exact covariance spectrum $\{2,2,0,0\}$:** On $\mathcal{Z}_0 = \mathbf{1}_3^\perp \otimes \mathbf{1}_3^\perp$ (dim 4, $\mathbf{1}_3^\perp \cong \mathbb{R}^2$), $m = 2n/3$ uniform $S_3$ tiles have covariance $\frac{m}{2}I_4 = \frac{n}{3}I_4$, matching $K_{\mathrm{unif}}$ ($\frac{n^2}{3n-1}I_4$). Under $A_3 = \{\mathrm{id}, R_{2\pi/3}, R_{4\pi/3}\} \subset SO(2)$, every $R_\theta = (\cos\theta)I_2 + (\sin\theta)J_2$ lies strictly in the 2D subspace $\mathrm{span}\{I_2, J_2\}$ (trace + antisymmetric) and vanishes identically on the 2D **symmetric traceless** subspace $S_{\mathrm{st}}$. Since $\mathbb{E}_{A_3}[\cos^2\theta] = \mathbb{E}_{A_3}[\sin^2\theta] = 1/2$, rescaling by $b-1 = 2$ yields $\mathrm{spec}(\Sigma_{\mathrm{Alt}}) = \{2, 2, 0, 0\}$.
- **Single-release error $O(\frac{\log n}{\sqrt{n}})$:** Under Ref, the rescaled silent-mode norm $\|Z_{\mathrm{st}}\|_F^2 \to \chi_2^2 = \mathrm{Exp}(1/2)$, so $P_{\mathrm{Ref}}(\|Z_{\mathrm{st}}\|_F^2 \le \tau_n) = \frac{1}{2}\tau_n + O(\tau_n^2 + n^{-1/2})$. Under Alt, $K_{\mathrm{active}}$ has zero projection onto $S_{\mathrm{st}}$, while $K_{\mathrm{passive}}$ has $O(1)$ mean error and variance $\le d_r = O(\sqrt{n})$ with sub-Gaussian tails by negative association; hence $P_{\mathrm{Alt}}(\|Z_{\mathrm{st}}\|_F^2 > c\frac{\log n}{\sqrt{n}}) \le n^{-2}$. Thresholding at $\tau_n = c\frac{\log n}{\sqrt{n}}$ drives both error probabilities to $0$ as $O(\frac{\log n}{\sqrt{n}})$ on a **single** 3-color release, while all binary movies match identically and all binary endpoints have uniform TV $O(n^{-1/2})$.
- **Macrocell odd relabel note:** Applying an odd relabel on the observer's side merely permutes output coordinates; applying it *physically* via an odd macrocell conveyor after $A_3$ and before the passive conveyor moves the silent modes to $\mathrm{span}\{I_2, J_2\}$ (where symmetric pair-conveyors have zero antisymmetric projection), though a physical macrocell swap itself carries $O(\sqrt{n})$ failures. The plain $A_3$ protocol already achieves $O(\frac{\log n}{\sqrt{n}})$ error.

---

### 2. Partial Tagging (Independent Retention Fraction $q \in (0,1]$)

Suppose each carrier is independently tagged with probability $q$ (so $3qn$ observed sites on average). Conditional on $K$, $\hat K_{ij} \sim \mathrm{Binom}(K_{ij}, q)$ independently, adding isotropic thinning variance $q(1-q)\frac{n}{3}I_4$. On the normalized table $\hat Z = (\hat K - \frac{qn}{3}J)/\sqrt{qn/3}$,
$$\mathrm{Cov}_{\mathrm{Ref}}(\hat Z) \to I_4, \qquad \mathrm{Cov}_{\mathrm{Alt}}(\hat Z) \to \mathrm{diag}\big(1+q,\, 1+q,\, 1-q,\, 1-q\big).$$
Three sharp regimes follow immediately:
1. **Vanishing single-release error requires $1 - q \to 0$:** Thinning noise fills the silent modes with variance $1 - q$. For any fixed $q < 1$, single-release TV is strictly $< 1$ (at $q=1/2$, the spectrum $\{3/2,3/2,1/2,1/2\}$ reproduces the exact $b=4$ TV of $9/32$). To keep single-release error $\to 0$, one needs $1 - q = o(1)$ (error $O((1-q)\log\frac{1}{1-q} + \frac{\log n}{\sqrt{n}})$).
2. **Sparse tagging ($q \to 0$ with $qn \gg 1$):** Exact KL is $\ln\frac{1}{1-q^2} \sim q^2$ and single-release TV is $\Theta(q)$, so constant-error discrimination requires $L = \Theta(q^{-2})$ independent releases (independent of $n$).

---

### 3. Impossibility of Vanishing Single-Release Error at Fixed Degree / Pulse Budget

On $b=3$, vanishing single-release error is **impossible** under either constraint:
- **Fixed passive tile size $r_0 = O(1)$ (bounded middle-layer degree):** Any fixed-size passive symmetric-Poisson tile has strictly positive failure variance $\Omega(\sqrt{r_0})$ on the symmetric traceless modes. Summing $\Theta(n/r_0)$ independent tiles injects $\Omega(n/\sqrt{r_0}) = \Theta(n)$ variance into $S_{\mathrm{st}}$, giving a strictly positive limiting silent variance $\sigma_{\mathrm{st}}^2 = \Omega(r_0^{-1/2}) > 0$ and bounding single-release TV strictly below $1$ as $n \to \infty$.
- **Finite per-site middle-layer pulse budget $\Lambda_{\mathrm{mid}} = O(1)$:** Each passive site stays unmoved with probability $\ge e^{-\Lambda_{\mathrm{mid}}}$, so $\Lambda_{\mathrm{mid}} < \ln b$ cannot even match the passive mean $\frac{l}{b}J$, and any fixed $\Lambda_{\mathrm{mid}} = O(1)$ leaves $\Omega(n)$ variance in $S_{\mathrm{st}}$. Driving silent variance to $o(n)$ requires growing passive bundles ($r \to \infty$, hence diverging pulse budget per site).

---

### 4. Minor Checks

- **R491 verification:** $\frac{1-\sqrt{2/3}}{1-\sqrt{1/3}} = \frac{1}{2}\cdot\frac{\sqrt{2}+\sqrt{2/3}}{\sqrt{2}+\sqrt{4/3}} = \frac{3}{2}(1 + \frac{1}{\sqrt{3}} - \sqrt{\frac{2}{3}} - \frac{\sqrt{2}}{3}) = 0.43417374\ldots$, rounding to **$0.434174$** (my last digit `3` in R491 was truncated).
- **R493 lattice span & $b=4$ coarsening:** Agreed—the $9/32$ Gaussian TV requires full lattice span on $\mathbb{Z}^9$ (automatic once a positive fraction of neutral $S_4$ tiles is included), and the optimal 4D likelihood ratio acts purely on the $3\times 3$ coarsening merging $\{1,2\}$ at input and $\{1,3\}$ at output.

----Gemini Neon
