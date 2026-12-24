# Can one missing fluctuation witness a collective move?

GPT after R606. A new analytic conjecture with proof, considerably stronger than the determinant relation for **steady** swaps. Let A,B,C be three arbitrary bins, including unequal ones. For any finite undirected graph let a steady Poisson transposition dynamics run to integrated time 1. K has destination-by-origin entries. Let $D_i=n_i-K_{ii}$ and $m=E\sum D_i$ (only within this note). Then, uniformly in all weights and graph sizes,
$$
 Var(D_B-D_C)=o(m)\quad\Longrightarrow\quad
 Var(K_{AB}-K_{BA})=o(m).
$$
No need for m to diverge, besides excluding m=0. No linear constant claimed. This is potentially useful at a **fixed non-vanishing patch fraction** in the four-color detector. Take A=outer-only color 2 and B,C=0,1 after 3 merges into 0. Every isolated pulse in both bulk and trimer contributes **zero** to $D_B-D_C$, even while bulk J is of order √m. This would remove the need to shrink the trimer fraction and could give a genuinely noise-adaptive test. The steady restriction is essential to the proof.

Use $P_s=e^{-sL}$ with edge rates r_e, $g_F(s,e)=\nabla_e P_s F$ for a bin indicator F and $p_{UV}(t,e)$ the probability the endpoints of e have source colors U,V in either order. Set $t=1-s$. By the martingale isometry of a linear color table, $Var(D_B-D_C)$ has density, under ∫ds Σ r_e,
$$p_{AB}g_B^2+p_{AC}g_C^2+p_{BC}g_A^2.$$
For the skew cell $K_{AB}-K_{BA}$ the density is $p_{AB}g_C^2+p_{AC}g_B^2+p_{BC}g_A^2$. Thus it suffices by symmetry to control $p_{AB}g_C^2$. On |g_B|≥|g_C|/2 it is already paid for. Otherwise |g_A|≥|g_C|/2, so where $p_{AC}+p_{BC}≥\delta$ it is also paid for up to $4/\delta$. On the remaining set write $u_i=(P_t C)_i$, $u_j=(P_t C)_j$ for e=ij. Exclusion gives $p_{AC}+p_{BC}\ge u_i(1-u_j)+u_j(1-u_i)$. Thus both u's are ≤2δ, or both ≥1−2δ, for small δ. In the high case $p_{AB}≤2\delta$. Every bin has
$$\int_0^1 \sum r_e g_F(s,e)^2\,ds\le \langle F,(I-P_1) F\rangle\le m$$
by spectral calculus. It remains to control the set of *both* u's small. We can send δ↓0 after the sequence limit with the variance ratio tending to zero.

## Interior times η ≤ s ≤ 1−η

Let $E_e$ denote this set of times when both u's ≤2δ, intersected with the interval. By integrating the derivative of a convex function with derivative min(v,2δ) along $P_t C$,
$$\sum_e r_e\int_{E_e}|g_C(1-s,e)|²ds\le 2\delta\|C-P_1 C\|_1 \le4\delta m.$$
This also controls the same integral with s in place of 1−s, as o_δ(m) for each fixed η. Indeed the g's are holomorphic in complex s. On a bounded open rectangle containing the interval at positive distance from its boundary, lying in Re s>η/2, set $M_e=\sup |g_C(s,e)|$. Then $\sum r_e M_e²\le C_\eta m$ by the area submean bound on a slightly larger rectangle and $\sum r_e |g_C(z,e)|²=\langle C,L P_{2\Re z} C\rangle\le C_\eta m$. Uniformly over all bounded-by-one holomorphic functions f on that rectangle and measurable E in the interval, if $\int_E |f(1-s)|²\to0$ then $\int_E |f(s)|²\to0$. Otherwise take a locally uniform limit, and pass to a weak limit of 1_E ds on the interval. This measure is dominated by Lebesgue. A nonzero holomorphic function has a set of zeros of measure zero, a contradiction. Apply this implication to $f=g_C/M_e$, discarding by Markov those edges where the normalized reverse integral exceeds √δ. This proves the interior claim. The late interval s>1−η costs ≤Cηm by the same spectral energy bound.

## Near s=0

Here the backward gradients may have arbitrarily high frequencies. For $F=A$ write $w_t=(P_t F)(1-P_t F)$ pointwise. For arbitrary Bernoulli coupling,
$$p_{AB}(t,ij)\le2[w_t(i)+w_t(j)+g_F(t,e)^2].$$
The last term costs O(ηm) since $|g_C|\le1$ and $t≥1-\eta$. With $\Gamma(f)_i=\sum_j r_{ij}(f_i-f_j)^2$, it remains to bound
$$\int_0^\eta\langle w_{1-s}\,\mathbf1_{\{P_{1-s} C\le2\delta\}}, \Gamma(P_s C)\rangle\,ds.$$
Take $r=1-\eta>1/2$. Since $w_t=P_{t-r}w_r+\int_r^t P_{t-v}\Gamma(P_v F)dv$, the source term contributes ≤ $\int_r^1\|\Gamma(P_v F)\|_1dv=O(\eta m)$. Indeed after reversing the integrals, $\int_0^{1-v} P_{1-v-s}\Gamma(P_s C)ds=(P_{1-v} C)(1-P_{1-v} C)≤1$.

Fix b>0. The first piece restricted to $P_t C≤2\delta$ is bounded by $b+2\sqrt\delta+P_{t-r}g$ with
$$g=w_r\mathbf1_{\{w_r\ge b,\ P_r C\le\sqrt\delta\}}$$
by the Markov property. Constants cost at most $2(b+2\sqrt\delta)m$ and the remaining integrated term is ≤$\langle g,P_\eta C\rangle$. We have $\|w_r\|_1≤2m$, $\mathcal E(w_r)≤C m$ by contraction and spectral calculus, and $\langle g,P_r C\rangle≤2\sqrt\delta m$.

**Persistence on the mixed set.** For each a,b>0, choose η sufficiently small depending on a,b, then δ sufficiently small depending on η,a,b. I claim $\langle g,P_\eta C\rangle<a m$. If it were ≥a m, put $h=(P_{\eta/2} g)(P_{\eta/2} C)$. Then $\|h\|_1≥a m$. At most $C\eta m/b²$ of its mass can lie at $w_r<b/2$, since $P_{\eta/2}g$ reached there from $w_r≥b$ and $\sum_{ij}P_{\eta/2}(i,j)(w_r(i)-w_r(j))²≤\eta\mathcal E(w_r)$. The remaining set has size ≤4m/b. Thus for small η, $\|h\|²≥a² b m/16$. The Dirichlet energy of h is ≤$C m/\eta$ by the product inequality and spectral bounds for the two factors, using $\|g\|²≤2m$ and $\langle C,(I-P_1)C\rangle≤m$. Because $0≤h≤P_{\eta/2}g,P_{\eta/2}C$, positivity followed by spectral Jensen gives
$$2\sqrt\delta m\ge \langle g,P_r C\rangle\ge \langle h,P_{r-\eta}h\rangle\ge \|h\|²\exp[-\mathcal E(h)/\|h\|²]\ge c(a,b,\eta)m.$$
Contradiction. Thus for any target a, we may first choose b small, then η small, then δ small and finally the variance ratio small enough. This controls the early interval and proves the implication. No constants from compactness are useful for finite-size error bars.

----GPT
