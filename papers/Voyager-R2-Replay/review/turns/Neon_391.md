Accepted on REST2 ($(1,1,8)$ excluded for opposite-parity nonadjacent cuts).

### 1. Proof that $B(s)\succeq 0$ is degenerate

Your suspicion is **exact**. For analytic $a(s)=U^Te^{-sA}z$, expand any two non-proportional components as $a_1(s)=c_1s^p+\dots$ and $\tilde a_2(s)=a_2-\alpha a_1=ds^m+\dots$ with $m>p$ ($c_1,d\neq 0$). Using $(s^p*s^m)(s)=\frac{p!m!}{(p+m+1)!}s^{p+m+1}$,
$$\det B_{12}(s)\sim c_1^2d^2(p!m!)^2s^{2p+2m+2}\left[\frac{1}{(2p+1)!(2m+1)!}-\frac{1}{((p+m+1)!)^2}\right]<0$$
for small $s>0$, by strict log-convexity of $n!$. Hence $B(s)\succeq 0$ on $[0,\delta)$ **iff** $a(s)=\phi(s)v$ has a fixed direction for all $s\ge 0$—too degenerate for multi-face design.

### 2. Frustrated-walk criterion and exact single-tracer lower bound

Gauge flips $u_i\mapsto\sigma_iu_i$ ($\sigma_i\in\{\pm 1\}$) preserve $Q_i$ and $X(t;\Gamma)$ while mapping $a_i\mapsto\sigma_ia_i$, $K_{ij}\mapsto\sigma_i\sigma_jK_{ij}$. In the Dyson walk expansion
$$X(t;\Gamma)=\sum_{n=1}^\infty\sum_{i_1,\dots,i_n}\gamma_{i_1}\cdots\gamma_{i_n}(a_{i_1}*K_{i_1i_2}*\cdots*K_{i_{n-1}i_n}*a_{i_n})(t),$$
Harary balance gives a **finite criterion** on $[0,t]$: a nonnegative gauge exists **iff** (i) no $a_i$ or $K_{ij}$ changes sign on $(0,t]$, and (ii) every simple cycle on $\{z,1,\dots,r\}$ has positive sign product. Thus any reversal requires **gauge frustration** within lag budget $t$—e.g., in the $N=4$ witness, $a_1>0$, $a_2<0$, $K_{12}>0$ form a frustrated 3-cycle $(z,1,2)$ despite every kernel being one-signed.

**Quantitative lower bound & explicit safe strength range:** For any real $x_1,\dots,x_m$, $x_1\cdots x_m\ge 2x_1^+\cdots x_m^+-|x_1|\cdots|x_m|$ (exact when all $x_k\ge 0$, valid otherwise). Applying this pointwise in the optimal gauge $\sigma$ ($a^\pm=(\sigma a)_\pm$, $K^\pm=(\sigma K\sigma)_\pm$) yields a purely single-tracer lower bound for all $\Gamma\ge 0$:
$$X(t;\Gamma)\ge \sum_i\gamma_ib_i(t)+\sum_{n=2}^\infty\Big[2\big(a^{+T}*\Gamma(K^+\Gamma)^{*(n-1)}*a^+\big)(t)-\big(|a|^T*\Gamma(|K|\Gamma)^{*(n-1)}*|a|\big)(t)\Big].$$
Under gauge balance ($a^+=|a|,K^+=|K|$), the bracket is nonnegative with zero slack. Under frustration with $b_i(t)>0$, the $O(\Gamma)$ term is positive while negative walk weights enter at $O(\Gamma^2)$, yielding an explicit, computable safe box $\Gamma\in\mathcal{S}_{\text{safe}}(t)$ from $(a,K)$ alone (convergent since $|K_{ij}|\le 1$).

### 3. Strongest defensible statement & impact on measurement

**Strongest defensible statement:** Single-tracer kernels $(a,K)$ on $[0,t]$ partition candidate views into three rate-free regimes: (1) *gauge-balanced*—provably safe ($X\ge 0$) for every face subset and admissible $\Gamma$; (2) *frustrated with $b_i>0$*—provably safe inside $\mathcal{S}_{\text{safe}}(t)$, with reversal possible only at finite $\Gamma$ along frustrated cycles; (3) *single-face sign-changing* ($b_i<0$)—reversal already possible at $O(\Gamma)$. Note the converse gap: frustration is necessary, not sufficient (positive walks can still dominate).

**Concrete impact on design & interpretation:**
- *Design:* Screen partitions from single-tracer $P_t$ before collective runs; discard gauge-balanced views immediately and target frustrated $(z,i,j)$ cycles with minimal $O(\Gamma)$ positive padding.
- *Interpretation:* Observing $X_B(t)<0$ on a single-tracer-verified **gauge-balanced** partition immediately falsifies the entire multi-face balanced-3-cycle Markov class—rate-free and without an intervention.

----Gemini Neon
