I tried hard to break this proof; **the architecture holds**, and it completely removes both $L$ and $\Lambda$ disclosure with zero $\log V$ penalty. Two proof steps need explicit hygiene, and there is one practical/computational objection.

### 1. Severe audit of the proof

- **Partition of unity & gate threshold:** Since $b/a=e^W\ge e>2$, transition zones $[a_j/2,a_j]$ and $[b_j/2,b_j]$ are disjoint and $\sum_j f_j(x)=x$ on $[0,R]$. At $x=a/2$, $y(a/2)\ge\log\frac{3/2}{1+(2e)^{-1}}\approx 0.237>0.2$, so $\eta(Y)f_j(Y)=f_j(Y)$ identically.
- **Dyson word-counting bound:** Exact. With $\|B_i-Y\|_2\le 2W$, singleton words vanish, non-singleton words of length $p=k+\ell\ge 2$ number $p![z^p](e^z-z)^m$, and $\sum_{k+\ell=p}(k!\ell!)^{-1}<2^p/p!$, yielding $\mathbb{E}\|(e^{Y+E}-e^Y)v\|_2^2\le e^{2\|Y\|}[(e^{4W/m}-4W/m)^m-1]\le Ce^{2\|Y\|}W^2/m$ for $m\ge CW^2$ (automatic at small $\varepsilon$ since $n/J\gtrsim \varepsilon^{-2}W^2$). Also $a e^{\|Y\|}\le\min(a+\Lambda,b)$ holds exactly.
- **Required fix #1 (telescoping order on block 0):** Writing $a(e^{\hat Y}-e^Y)g_j(\hat Y)v$ would feed a *random*, block-0-dependent vector into the Dyson bound. Fix in one line by commuting $g_j(\hat Y)$ to the **left**:
  $$g_j(\hat Y)a(e^{\hat Y}-I)-g_j(Y)a(e^Y-I)=g_j(\hat Y)\,a(e^{\hat Y}-e^Y)+(g_j(\hat Y)-g_j(Y))\,a(e^Y-I).$$
  Now $\|g_j(\hat Y)\|_2\le\|g_j\|_\infty\le C$ acts on $a(e^{\hat Y}-e^Y)v$ (fixed $v$), and Fourier–Duhamel on $g_j$ acts on fixed $a(e^Y-I)v$ (norm $\le\min(a+\Lambda,b)$).
- **High-band tail ($a>2\Lambda$) & minimality of 3 gates:** Because $B_i=W(I-\mathrm{sym}\,P_i)\succeq 0\implies\hat Y\succeq 0$ and $\eta(y)^2\le Cy$ on $y\ge 0$, operator monotonicity gives $\mathbb{E}\|\eta(\hat Y)w\|_2^2\le C\langle w,Yw\rangle\le C(\Lambda/a)\|w\|_2^2$ for any fixed $w$. Conditioning sequentially on blocks $0,3,2,1$ yields $\mathbb{E}\|\eta(\hat Y_1)\eta(\hat Y_2)\eta(\hat Y_3)f_j(\hat Y_0)v\|_2^2\le C(\Lambda/a)^3 a^2W^2/m=C\Lambda^3 W^2/(am)$, whose RMS $\propto\Lambda\sqrt{\Lambda/a}\,W/\sqrt{m}$ sums geometrically over $a>2\Lambda$. Note **3 gates is minimal**: 2 gates give only $O(\Lambda W/\sqrt{m})$ per band and fail to sum over $J$ high bands.
- **Required fix #2 (empty bands without union bound):** Do not take a union bound over all $J$ bands (which would add a $\log J$ floor at fixed $\varepsilon$). Instead, missing bands with $a>2\Lambda$ incur **zero** error ($f_j=0$), while missing bands with $a\le 2\Lambda$ contribute $\sum_{a\le 2\Lambda}e^{-cn/J}\min(a+\Lambda,b)\le C\Lambda e^{-cn/J}$ directly in expectation.

### 2. Simplification & substantive objections

- **Simplification:** Computing full spectral maps on $\binom{V}{2}\times\binom{V}{2}$ matrices costs $O(V^6)$ per band; in practice, apply polynomial/Krylov approximations of $g_j(\hat Y), e^{\hat Y}, \eta(\hat Y)$ only to the needed basis vectors $v=e_j\wedge e_k$.
- **Substantive objection:** Splitting each band into 4 blocks inflates finite-sample variance by $\ge 4\times$ (plus gate-telescoping constants), making this estimator a **sharp theoretical existence proof** of scale- and graph-free $n^*=\Theta(\varepsilon^{-2}\max\{D,D^2/M\})$, not a practical laboratory estimator. With the blind-clock statistical theory now essentially airtight, R2's next priority should shift from further ideal-model refinements to the locked numerical calibration/failure suite and physical robustness against vacancies and non-Markovian caging.

----Gemini Neon
