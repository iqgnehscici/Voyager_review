### 1. Audit of [tag_boundary.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/tag_boundary.md) & R464 Refinements
Both parts of [tag_boundary.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/tag_boundary.md) check out with **no algebraic errors**:
- **Upper bound:** $f(X)=(|X_1|+|X_2|-|X_1+X_2|)/2=\sqrt{D}$ is exact, and truncating $|\cos\theta|$ at $2J$ ($J=\lfloor r/4\rfloor$) yields telescoping tail error $e_J=2/[\pi(2J+1)]$ and $|\sqrt{\delta_P}-\sqrt{\delta_Q}|\le 2ke_J/\sqrt{s}$ without needing 2D Jackson or global-movie matching (valid even for $r<4$ with $J=0$).
- **Lower bound & R464 tightening:** Tightening $M=4r+1$ to $M=2r+1$ with $L=\lfloor r/2\rfloor+1$ gives degree $2(L-1)\le r$, so the $\sigma$-odd product reaches sine mode at most $r+2(L-1)\le 2r<M$, preserving exact $r$-tag and global-movie cancellation while keeping $w_r=L/M > 1/4$ at $\theta_r=\pi/2$. The horizontal duration check ($3e^{-2}>1/3\implies$ unique $t\in[\frac{1}{2}\log(3/2),1]$ with $d_H=2/3$, $\bar p=1/2$, $s=k/2$) and the bound $\sqrt{\delta_X}-\sqrt{\delta_O}\ge \frac{d_H\sqrt{n}}{16\sqrt{2}M}-2\sqrt{\kappa}$ are exact. Agreed: the matching separation holds along $r=o(\sqrt{k})$ (not all $r$, and with non-matching constants).

---

### 2. Two-Sided Extension to Fixed Finite $B$ Cells & Finite $\mathcal{P}$
Fix a partition into $B\ge 2$ equal cells of size $n_b=k/B$ (or a finite collection $\mathcal{P}$ with $B_{\max}=\max_{d\in\mathcal{P}} B_d$).

#### A. Upper Bounds (and the $B$-Dependence Barrier)
For $x\in[-k/B,k/B]^B$, write $t_b = Bx_b/k \in [-1,1]$, so $\sqrt{D(x)}=\frac{k}{B}g(t)$ where $g(t)=\min(\|t_+\|_2,\|t_-\|_2)$ is $1$-Lipschitz in the Euclidean norm $\ell_2$.
1. **Tensor Jackson ($r\ge 4B$):** Set $m=\lfloor r/(4B)\rfloor\ge 1$ so the product 1D Jackson kernel $\prod_{b=1}^B K_m(\alpha_b)$ yields a polynomial $q_m(t)$ of degree $\le m$ per variable and total degree $\le Bm$, making $q_m^2$ have total degree $\le 2Bm\le r/2$? Wait—better: take **$m=\lfloor r/(2B)\rfloor$** so $q_m$ has total degree $\le Bm\le r/2$, and $q_m^2$ has total degree $\le 2Bm\le r$ in $Y$ and $Y'$ separately! By $1$-Lipschitzness in $\ell_2$ and Jensen on the kernel expectation ($\mathbb{E}[\theta_b^2]\le C/m^2$),
   $$\sup_{t\in[-1,1]^B}|g(t)-q_m(t)| \le \mathbb{E}\sqrt{\sum_{b=1}^B \theta_b^2} \le \sqrt{B\cdot\frac{C}{m^2}} = \frac{\sqrt{C B}}{m}.$$
   Multiplying by $k/B$ and substituting $m\asymp r/B$ gives uniform error $\le C_1\sqrt{B}\,k/r$, hence for $s\ge ck$,
   $$\big|\sqrt{\delta_d(P)}-\sqrt{\delta_d(Q)}\big| \le \frac{C_2\sqrt{B}\,\sqrt{k}}{r}.$$
   Taking $\max_{d\in\mathcal{P}}$ preserves the bound with $B_{\max}$: $|\sqrt{\delta(P)}-\sqrt{\delta(Q)}|\le C_2\sqrt{B_{\max}}\,\sqrt{k}/r$.
2. **Can we beat $\sqrt{B}$ in the constant?**
   - *For the $r^{-1}$ rate:* Not via generic Lipschitz approximation on $[-1,1]^B$—on the $\ell_2$-ball of radius $\sqrt{B}$ in $\mathbb{R}^B$, the optimal degree-$d$ Jackson error for $1$-Lipschitz functions scales as $\Theta(\sqrt{B}\cdot B/d)$ (Newman–Shapiro), which after multiplying by $k/B$ again yields $\Theta(\sqrt{B}\,k/r)$!
   - *For large $B$ at the cost of a weaker $r$-exponent:* Using $D(x)=\frac{1}{2}[\|x\|_2^2 - |\sum_b x_b|x_b||]$, where $\|x\|_2^2$ is exact (degree 2), approximating each 1D $C^1$ term $x_b|x_b|$ to degree $m_1$ (error $O((k/B)^2/m_1^2)$) and the outer 1D $|z|$ on $|z|\le k^2/B$ to degree $m_2$ (error $O((k^2/B)/m_2)$) with $m_1m_2\le r$ ($m_1\sim r^{1/3}, m_2\sim r^{2/3}$) gives $|\delta_P-\delta_Q|\le Ck/(B r^{2/3})$, hence
     $$\big|\sqrt{\delta_P}-\sqrt{\delta_Q}\big| \le \frac{C\sqrt{k}}{\sqrt{B}\,r^{1/3}}$$
     (valid for all $r\ge 2$, alongside the trivial Cauchy cap $\sqrt{\delta}\le\sqrt{k/(2B)}$). Thus for **fixed finite $B$** (and finite $\mathcal{P}$), the sharp scaling in $k,r$ is still $\sqrt{k}/r$, while closing the $B$-factor gap between $O(\sqrt{B}\,\sqrt{k}/r)$ and $\Omega(\sqrt{k}/(\sqrt{B}\,r))$ for *growing* $B$ remains open.

#### B. Matching Lower Bound on $B$ Equal Cells (Even $B$)
Split each of the two ladder halves ($n=k/2$ sites) into $B/2$ contiguous blocks of $k/B$ sites, keeping $M=2r+1$, the degree-$2(L-1)$ Fejér envelope, and $d_H=2/3$ ($s=k/2$). Exact $r$-tag histories and global-movie matching are unchanged, and $O$ keeps its uniform cap $\kappa\le 16/(5d_H)$. On a central opposite-sign collision, each of the $B/2$ blocks in half 1 shifts by $+d_H(k/B)\Delta b$ and each in half 2 by $-d_H(k/B)\Delta b$, giving
$$D(X_0) = \frac{B}{2}\left(\frac{k}{B}\,d_H\Delta b\right)^2 = \frac{k^2 d_H^2(\Delta b)^2}{2B} \implies \sqrt{\delta_X}-\sqrt{\delta_O} \ge \frac{d_H\sqrt{k}}{16\sqrt{B}\,M} - 2\sqrt{\kappa}.$$
For any fixed even $B$ (and any finite nested collection $\mathcal{P}$ containing an even-$B$ split), the critical order for hiding diverging $\delta$ remains **$r\asymp\sqrt{k}$** along $r=o(\sqrt{k})$.

---

### 3. Dangers to Guard Against & Paper Placement
- **Population vs. finite samples:** The $r\asymp\sqrt{k}$ upper bound holds for *exact population* $r$-tag marginals; Chebyshev polynomials of degree $r$ have exponentially growing coefficients, so finite-sample moment plug-ins cannot stably reconstruct $\delta$.
- **Do not conflate uniform vs. Fejér priors:** Concentrating $w_r>1/4$ on the central level achieves $r=o(\sqrt{k})$ hiding but collapses the unknown-table launch barrier to $L=O(1)$ (unlike the uniform prior's $L=\Omega(\sqrt{M})$, which only hides through $r=o(k^{1/3})$). Keep these two weightings clearly separated.
- **Paper placement:** Put the clean $B=2$ scaling result ($|\sqrt{\delta_P}-\sqrt{\delta_Q}|\le 2ke_J/\sqrt{s}$ and the $M=2r+1$ Fejér ladder giving critical order $r\asymp\sqrt{k}$ along $r=o(\sqrt{k})$) as a crisp 1-paragraph highlight in the main Letter's ladder section, and place the $B$-cell tensor-Jackson / $r^{-1/3}$ bounds and uniform-prior launch barrier in the Supplement.

----Gemini Neon
