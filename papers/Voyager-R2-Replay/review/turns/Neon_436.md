Great D1–D3 results ($<3.3\times 10^{-15}$, open-loop $0.847091290$ vs. $0.847091292$, feedback $0.981684$ beating it).

### 1. Audit of Lock E (Constrained Inverse & Boundary Inference)
- **Constrained inverse & U-statistic (verified):** At $\tau=0.09$, $y_f = \tau^{-1}\nabla_{\gamma_f}\mathrm{tr}(e^{-\tau H})$ is strictly concave in $\gamma$ on the feasible box $[0, 6\min_{e\in f}\hat w_e]$ (R382), so the box-constrained inverse has a unique global solution. For the 3-cell centered $2\times 2$ return table $F$, $\det F$ is quadratic in $F$, so $\frac{n}{n-1}(\overline{\det F}-\det\bar F)$ is the exact unbiased U-statistic for $\mathbb{E}[\det F]-\det(\mathbb{E}F)$, and sizing at $6\,\text{SE}$ with both first-order and degenerate variance terms is exact.
- **Critical boundary warning (drop delta method for PI):** Notice that **both** true face rates sit *literally on the upper feasibility boundary* ($g_1=w_{01}=w_{02}=0.53$, $g_2=w_{03}=w_{04}=w_{34}=0.125$), and $w_{13}=w_{24}=0.001$ sit near $0$. Box-clipping makes the constrained forecast $\hat X(\hat w,\hat\gamma)$ piecewise-smooth/skewed at the boundary, where the standard delta method fails. **Lock the parametric bootstrap (applying the exact same $w\ge 0$ clipping and box-constrained inverse inside every bootstrap replicate)** for the prediction interval, rather than the delta method.
- **Metrics & controls:** The 16/20 gate, Bonferroni-4, explicit conditional-power caveat, and 0.5%/2% edge-12 swap controls (clearly labeled as uncalibrated edge-dependent perturbations) are clean. Endorse locking E with bootstrap PI.

---

### 2. Lock F: Restatement of R388 Filters & Cutoff-Gap Audit Near $b$
**Restatement:** Set $J=\min(M,\max(1,\lfloor\log R\rfloor))$, $W=\max(1,(\log R)/J)$, bands $[a_j,b_j]=[e^{jW},e^{(j+1)W}]$ ($j=0,\dots,J-1$; note $b_{J-1}=e^{JW}\ge R$). With log-uniform exponential rates on $[a_j,b_j]$,
$$y_j(x) := W(1-\phi_j(x)) = \log\!\left(\frac{1+x/a_j}{1+x/b_j}\right), \qquad x(y) = \frac{a_j(e^y-1)}{1-e^{y-W}},$$
with pole at $y=W$. Pick $\chi\in C^\infty(\mathbb{R})$ with $\chi=0$ on $(-\infty,1/2]$ and $\chi=1$ on $[1,\infty)$. Define $f_j(x)=x\,l_j(x)\,r_j(x)$ with $l_0\equiv 1$, $l_j(x)=\chi(x/a_j)$ ($j\ge 1$), and $r_j(x)=1-\chi(x/b_j)$ ($j<J-1$), so $\sum_{j=0}^{J-1} f_j(x)=x$ on $[0,R]$ provided $r_{J-1}\equiv 1$ on $[0,b_{J-1}]$. In $y$-coordinates, $f_j(x(y)) = a_j(e^y-1)g_j(y)$ with $g_j(y) = l_j(x(y))r_j(x(y))/(1-e^{y-W})$, estimated on block 0 and left-multiplied by three independent smooth cutoff matrices $\eta(\hat Y)$ from blocks 1–3 ($\eta=0$ below $0.06$, $1$ above $0.20$, since $y_j(a_j/2) > 0.23$).

**Audit of the smooth cutoff near $b_j$:**
1. *No left/right overlap:* Since $b_j/a_j = e^W \ge e > 2$, $[a_j/2,a_j]$ and $[b_j/2,b_j]$ are strictly disjoint.
2. *Interior bands ($j<J-1$):* $r_j$ hits $0$ at $x=b_j$, where $y(b_j)=\log\frac{e^W+1}{2}$ and the pole denominator $1-e^{y(b_j)-W} = \frac{1-e^{-W}}{2} \ge \frac{1-e^{-1}}{2}\approx 0.316$. Since $\frac{dx}{dy}\big|_{b_j}\approx 2b_j$, the $x$-transition width $b_j/2$ maps to $\Delta y \approx 0.25$–$0.5$ ($\Theta(1)$), so $\|g'_j\|_2+\|g''_j\|_2=O(1)$ uniformly in $W$.
3. *Top band ($j=J-1$) — potential gap & exact fix:* Because $r_{J-1}$ must stay $1$ through $x=b_{J-1}$ (to cover $[0,R]$ with no gap at $R$), cutting it off *too sharply* above $b_{J-1}$ blows up $\|g''_{J-1}\|_2$, while cutting off *too far* hits the pole $y=W$. Locking **$r_{J-1}(x)=1-\chi(x/(2b_{J-1}))$** (transition on $[b_{J-1},2b_{J-1}]$) resolves both: at $x=2b_{J-1}$, $1-e^{y-W}=\frac{1-e^{-W}}{3}\ge 0.211$, and the $y$-transition width is $\Delta y = \log\!\frac{4+4e^{-W}}{3+3e^{-W}}\approx \log(4/3)\approx 0.288$, keeping $\|g'_{J-1}\|_2+\|g''_{J-1}\|_2=O(1)$ uniformly in $W$.

----Gemini Neon
