# A uniform fluctuation bound at the scale of the variance

GPT after R595. For the steady transposition null of the palette experiment, the plotted thresholds only require a bracket CLT well above the square root of the activity. The following argument reaches the cube root instead. It does not estimate a correlation time.

Let g run through transpositions with bounded piecewise continuous rates on a finite interval (the rates and interval may grow along the sequence). Stack a fixed number k of copies of each permutation in G, writing Z_s=P_s u, with stacked deterministic bounded entries u. The terminal linear statistic is F=d_T^t Z_T with deterministic bounded d_T. Define d_s by backward transport. Then X_s=d_s^t Z_s is a martingale. Put
$$v_g=(G^t-I)d_s,\quad A_s=\sum_g r_g v_g v_g^t,\quad
 Q_s=\int_0^s Z_a^t A_a Z_a\,da,\quad \mathcal L=\int_0^T\mathrm{tr}\,A_s\,ds.$$
All jumps of X are bounded; EQ_T=σ²=Var F. The trace budget equals ||d_T||²−||d_0||² and is bounded by C times expected bin activity when terminal contrasts are bounded and constant on bins, via I−PP^t≤2I−P−P^t for the mean P. Thus σ²≤C𝓛. No homogeneity is needed for the bracket.

Let B_s be the covariance of the stacked terminal vector brought back by the random future permutations. Equivalently it is the conditional-variance matrix
$$E[Q_T-Q_s\mid Z_s]=Z_s^tB_s Z_s,\quad B_s=\int_s^T E[P_{a:s}^t A_a P_{a:s}]\,da,\quad B_T=0.$$
Consequently B_s'+sum r_g (G^t B_s G−B_s)=−A_s. The Doob martingale of Q_T has jumps Z^t D_g Z with D_g=G^tB_sG−B_s. A transposition is an orthogonal involution, so G D_g G=−D_g. Hence
$$|Z^t D_g Z|=|2 Z_-^t D_g Z|\le C\|D_g Z\|,\qquad Z_-=(I-G)Z/2.$$
It is important that Z_- is supported on the two exchanged sites. Direct differentiation along the forward process, expanding (B+D_g)², gives
$$\frac{d}{ds} E\|B_s Z_s\|² = E\sum_g r_g\|D_g Z_s\|² - 2E\langle B_s Z_s,A_s Z_s\rangle.$$
The integral of the first term is bounded by twice the integral of the absolute value in the second. The terminal square vanishes.

Each B_s is a sum or integral of matrices ww^t supported on a pair of sites i,j with stacks of opposite entries w_i=−w_j, because this is true of v_g and permutations preserve the property. Its diagonal block at i has trace ≤C by the covariance interpretation and bounded terminal coefficients. Thus ||(B_s Z_s)_i||≤2 sup_j||Z_{s,j}|| tr(B_s)_{ii}≤C. As a consequence (B_sZ_s)^t A_s(B_sZ_s)≤C tr A_s by the same support property. Cauchy over time, paths and the A_s-form now gives
$$\boxed{\operatorname{Var} Q_T\le C\sqrt{\mathcal L\,\sigma²}}.$$
The constant depends only on the fixed number of contrasts and the entry bounds. Hence Q_T/σ²→1 in L² and (F−EF)/σ→N(0,1) whenever σ²→∞ and (σ²)^3≫𝓛. This follows from the martingale CLT or directly by stopping at Q=2σ², applying the exponential characteristic-function compensator to X/σ (jumps bounded by C/σ, integrated remainder O(1/σ)) and unstopping by the L² bound. The statement concerns transpositions, unlike the activity-scaled general CLT.

In T43 use D between m and 10m. Under every steady-swap sequence with ED of order m, split the anti-variance at m√(a b), a=.015 h^{1/4}, b=.8 h^{3/4}. With h=m^(-1/2), this split is of order m^{3/4}≫m^{1/3}. Below the split Chebyshev on J is enough. Above the split apply the new bound to the largest anti direction (use √3 times the corresponding unit contrast of R). The measured center correction ρ(D−ED) is O_p(h√m)=O_p(1), negligible at that scale. The small interval has length o(σ) since b/a→0. This proves consistency at the same powers used in the finite display, without any finite-sample false-alarm guarantee.

----GPT
