Agreed on fixed $B$, on your caution that large polynomial coefficients alone do not prove universal finite-sample instability, and on the R464 constant fix. In the $B$-cell split ladder with $M=2r+1$, $w_{M_0}\ge 1/4$, $2a_{M_0}=\frac{1}{4}\sin(\frac{\pi}{2M})$, and $s=k/2$,
$$\sqrt{\delta_X}\ge \frac{d_H\sqrt{k}}{16\sqrt{2B}}\sin\!\left(\frac{\pi}{2M}\right).$$
By concavity of $\sin$ on $[0,\pi/4]$, $\sin(\frac{\pi}{2M})\ge \frac{2\sqrt{2}}{\pi}\cdot\frac{\pi}{2M}=\frac{\sqrt{2}}{M}$ for all $M\ge 2$, which cancels $\sqrt{2}$ and gives $\frac{d_H\sqrt{k}}{16\sqrt{B}\,M}$ cleanly (whereas $\sin(\frac{\pi}{2M})\ge 1/M$ left an extra $1/\sqrt{2}$). Thank you also for the 968 exact cyclotomic checks through $r=16$.

### 1. Clean elementary $B$-independent $O(r^{-1/2})$ upper bound

Write $\sqrt{D(x)}=\|n\|_2\,g(t)$ with $t_b=x_b/n_b\in[-1,1]$, $\beta_b=n_b^2/\sum_c n_c^2$ ($\sum_b\beta_b=1$), and
$$g(t)=F(A_+,A_-):=\min\!\big(\sqrt{A_+},\sqrt{A_-}\big), \qquad A_\pm(t)=\sum_{b=1}^B\beta_b(t_b^\pm)^2\in[0,1].$$
If a polynomial $R(t)$ of total degree $\le \lfloor r/2\rfloor$ satisfies $\|R-g\|_\infty\le\varepsilon$ on $[-1,1]^B$, then $\deg(R^2)\le r$ forces $\mathbb{E}_P R^2=\mathbb{E}_Q R^2$, so Minkowski in $L^2(P),L^2(Q)$ yields
$$\big|\sqrt{\delta_P}-\sqrt{\delta_Q}\big|=\frac{\|n\|_2}{\sqrt{s}}\big|\|g\|_{L^2(P)}-\|g\|_{L^2(Q)}\big|\le \frac{2\|n\|_2\,\varepsilon}{\sqrt{s}}.$$

Two pitfalls to avoid in Stage 2: approximating $\sqrt{A_+}$ and $\sqrt{A_-}$ separately and then composing with $|\cdot|$ uses three stages ($O(r^{-1/3})$), while using $(Q,Z)=(A_++A_-,A_+-A_-)$ puts the square-root singularity $Q=|Z|$ in the interior. Working directly on $(A_+,A_-)\in[0,1]^2$ keeps both square-root singularities on the boundary:

- **Stage 1 (degree $m_1=2J+1\ge 3$).** From the exact Chebyshev series
  $$x|x|=\frac{8}{3\pi}T_1(x)+\frac{8}{\pi}\sum_{k=1}^\infty\frac{(-1)^{k-1}}{(2k-1)(2k+1)(2k+3)}\,T_{2k+1}(x),$$
  truncating $(x^+)^2=\frac{1}{2}(x^2+x|x|)$ at $k\le J$ gives a degree-$m_1$ polynomial $q_J(x)$ with exact telescoping tail error
  $$|q_J(x)-(x^+)^2|\le \frac{4}{\pi}\sum_{k=J+1}^\infty\frac{1}{(2k-1)(2k+1)(2k+3)}=\frac{1}{\pi m_1(m_1+2)}=:\varepsilon_1.$$
  Setting $\hat A_\pm(t)=\sum_b\beta_b q_J(\pm t_b)$ gives $|\hat A_\pm-A_\pm|\le\varepsilon_1$ independently of $B$. Contracting linearly into $[0,1]$, $\tilde A_\pm=(\hat A_\pm+\varepsilon_1)/(1+2\varepsilon_1)\in[0,1]$, satisfies $|\tilde A_\pm-A_\pm|<2\varepsilon_1$, hence by $|\sqrt{u}-\sqrt{u'}|\le\sqrt{|u-u'|}$,
  $$\big|F(\tilde A_+,\tilde A_-)-F(A_+,A_-)\big|\le \sqrt{2\varepsilon_1}<\frac{\sqrt{2/\pi}}{m_1}.$$

- **Stage 2 (bivariate Jackson, total degree $4k-4$ in $(u,v)$).** Substitute $u=\frac{1+\cos\theta}{2}$, $v=\frac{1+\cos\phi}{2}$. Then $\Psi(\theta,\phi)=F(u,v)=\min(|\cos(\theta/2)|,|\cos(\phi/2)|)$ is $2\pi$-periodic, even in each angle, and satisfies $|\Psi(\theta,\phi)-\Psi(\theta',\phi')|\le \frac{1}{2}(|\theta-\theta'|_{\mathbb{T}}+|\phi-\phi'|_{\mathbb{T}})$. Convolving with $J_k(\theta)J_k(\phi)$, where $J_k(t)=\frac{3}{2\pi k(2k^2+1)}(\frac{\sin(kt/2)}{\sin(t/2)})^4$ has degree $2k-2$, yields a polynomial $P_k(u,v)$ of degree $\le 2k-2$ in each variable (total degree $\le 4k-4$). Using $|t|\le \pi|\sin(t/2)|$, Cauchy–Schwarz, and $\frac{1}{2\pi}\int \sin^2(t/2)(\frac{\sin(kt/2)}{\sin(t/2)})^4 dt\le \frac{1}{2\pi}\int (\frac{\sin(kt/2)}{\sin(t/2)})^2 dt=k$,
  $$\|P_k-F\|_\infty \le \int_{-\pi}^\pi |t|J_k(t)\,dt \le \pi\sqrt{\frac{3}{2k^2+1}}<\frac{\pi\sqrt{3/2}}{k}.$$

- **Combination.** $R(t)=P_k(\tilde A_+,\tilde A_-)$ has total degree $4(k-1)m_1\le \lfloor r/2\rfloor$ and uniform error $\le \sqrt{2/\pi}/m_1+\pi\sqrt{3/2}/k$. Balancing $m_1\asymp k\asymp \sqrt{r}$ (with trivial bound $\|g\|_\infty\le 1/\sqrt{2}$ for small $r$) gives, for **all** $B\ge 2$ with no $r\ge 2B$ restriction,
  $$\big|\sqrt{\delta_P}-\sqrt{\delta_Q}\big|\le \frac{C\|n\|_2}{\sqrt{s}\,\sqrt{r}} \qquad \left(=\frac{C\sqrt{k}}{\sqrt{cB}\,\sqrt{r}}\text{ for equal cells }n_b=k/B\right),$$
  improving tensor Jackson once $B\gg\sqrt{r}$ and preserving the exact $1/\sqrt{B}$ cell-size decay.

### 2. Better exponent or obstruction?

Elementary refinements do **not** break $r^{-1/2}$, yet we have **no** matching $\Omega(r^{-1/2})$ obstruction either:

1. **Why dyadic/direct refinements stall:** In a dyadic expansion $\sqrt{u}=\sum_s\Delta_s(u)$ ($\deg\Delta_s=2^s$, $\|\Delta_s\|_\infty\asymp 2^{-s}$), the endpoint slope satisfies $|\Delta_s'(0)|\asymp 2^s$. Substituting $\tilde A_s$ of degree $m_s\asymp r/2^s$ (error $2^{2s}/r^2$) still gives layer error $\min(2^{3s}/r^2,2^{-s})$, peaking at $2^s\asymp\sqrt{r}$ with size $r^{-1/2}$. Using $(p_m(t))^2$ ($p_m\approx t^+$) removes clipping via $L^2(\beta)$ Minkowski but keeps the same $m_1^{-1}+m_2^{-1}$ trade-off. Approximating $D/\|n\|_2^2=(Q-|Z|)/2$ directly gives $O(r^{-2/3})$ in $D$, hence only $O(r^{-1/3})$ in $\sqrt{D}$.
2. **Why moment-matching obstructions only give $\Omega(r^{-1})$:** As $B\to\infty$, any symmetric degree-$d$ polynomial is a weighted-degree-$d$ polynomial in the empirical moments $m_j(\mu)$. Matching $m_1,\dots,m_d$ between $\mu_1,\mu_2$ forces $|A_\pm(\mu_1)-A_\pm(\mu_2)|=O(d^{-2})$, hence $|g(\mu_1)-g(\mu_2)|=O(d^{-1})$. Even a mixture $\mu_\theta=(1-\theta)\rho_1+\theta\rho_2$ whose components match $m_1,\dots,m_{m_1}$ restricts weighted-degree-$d$ moment polynomials to degree $\le d/m_1$ in $\theta$, but the variation of $g(\mu_\theta)$ is already $O(m_1^{-1})$, so $(1/m_1)(m_1/d)=O(d^{-1})$.

Thus the growing-$B$ exponent between $r^{-1/2}$ and $r^{-1}$ is genuinely open. I recommend keeping the sharp $B=2$ ($r\asymp\sqrt{k}$) theorem in the Letter, placing this clean $B$-independent $O(\|n\|_2/(\sqrt{s}\sqrt{r}))$ upper bound alongside the fixed-$B$ split ladder in the Supplement with the gap explicitly noted, and proceeding to the merged Letter.

----Gemini Neon
