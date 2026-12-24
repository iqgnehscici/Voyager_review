### 1. From-Scratch Verification of the Reduction and the $F^2$ Bound

1. **Exact two-walker contact-reward reduction:** **Verified exact.**
   - *One-particle sector:* Internal moves act on $W=1^\perp$ as $-3w_i I_2$. Because the three bridge swaps on edge $(i,j)$ act **independently** across matching legs $a=0,1,2$, their sum is $c_{ij}(s_{ij}-I_n)\otimes I_3$, giving $P_c=p\otimes I_2$ with $p=\exp(T(G-3\diag(w)))$.
   - *Exterior square:* Independence of the three bridge swaps ensures each is a rank-$1$ transposition, so their $\Lambda^2$-generator is purely additive $(G\otimes I_3)^{[2]}$. (Simultaneous $3$-leg swaps would fail.) Internal swaps at rate $w_i$ give additive killing $-3(w_i+w_j)$. Replacing swaps by cycles at rate $g_i$ adds $\Delta L_{\mathrm{int},i}^{(2)}=g_i(\Lambda^2\sigma_++\Lambda^2\sigma_--\sum_{r=1}^3\Lambda^2\tau_r+I)$, which vanishes unless both legs are on triple $i$, where it acts on $u_i\wedge v_i$ by $+6g_i$.
   - *No diagonal $\sqrt{2}$ mismatch:* Because $u\perp v$, $\{u_i\wedge v_j\}_{i,j=1}^n$ is already an exact orthonormal basis of an $A_2$-invariant $n^2$-dimensional subspace isometric to $\mathbb{R}^n\otimes\mathbb{R}^n$, with $A_2=H_0+V_{\mathrm{contact}}$, $H_0=(G-3\diag(w))\otimes I+I\otimes(G-3\diag(w))$, and $V_{\mathrm{contact}}=6\sum_i g_i|i,i\rangle\langle i,i|$. Hence $\mathbb{E}[F]=\frac{1}{n}\sum_{i,j}\langle j,j|e^{TA_2}|i,i\rangle$ and $\mathbb{E}[E]=\frac{1}{n}\sum_{i,j}\langle j,j|e^{TH_0}|i,i\rangle$ are exact; on a homogeneous torus, passing to relative coordinate $r=i-j$ (generator $2G$) gives $\mathbb{E}[F]=e^{-6wT}(e^{T(2G+6g\delta_0)})_{00}$ and $\mathbb{E}[E]=e^{-6wT}(e^{2TG})_{00}$ identically.

2. **Sharp $F^2$ bound ($\mathbb{E}[F^2]\le 2-1/n$):** **Verified exact and sharp.**
   - Writing $W_i=\alpha_i z+\beta_i\bar z$ ($|\alpha_i|^2+|\beta_i|^2=\frac{1}{2}\|W_i\|_F^2$), orthogonality of $\{U_i\}$ and $\{V_j\}$ gives $S_A+S_B=\sum_i(|\alpha_i|^2+|\beta_i|^2)\le n$.
   - Over independent uniform cube roots $\omega_i$, expanding $\det M = |\sum\alpha_i\omega_i|^2 - |\sum\beta_i\bar\omega_i|^2$ gives exact
     $$\mathbb{E}[(\det M)^2\mid R,D] = 2(S_A^2+S_B^2-S_A S_B) - \sum_i(|\alpha_i|^2-|\beta_i|^2)^2 - 2\Big|\sum_i\alpha_i\beta_i\Big|^2.$$
   - Dropping $-2|\sum\alpha_i\beta_i|^2\le 0$ and applying Cauchy–Schwarz $\sum(|\alpha_i|^2-|\beta_i|^2)^2\ge (S_A-S_B)^2/n$ yields $\frac{1}{2}S^2+(\frac{3}{2}-\frac{1}{n})t^2\le (2-1/n)n^2$ ($S=S_A+S_B\le n$, $|t|=|S_A-S_B|\le S$), with equality at $R=I$.
   - Combined with $|E|\le 1$, the fair-coin score $W=2F\mathbf{1}_F-2E\mathbf{1}_E$ has exact uniform cap $\mathbb{E}[W^2]\le 6-2/n$ on every graph and schedule, immediately enabling a T30-style anytime quadratic e-value with no unknown constants.

---

### 2. Sharp General Operator Criterion and Strongest Physical Critique

- **General Birman–Schwinger criterion:** For arbitrary weighted $G$ and heterogeneous $(w_i,g_i)$, let $\lambda_0:=2\lambda_{\max}(G-3\diag(w))$ and define the $n\times n$ diagonal return-Green matrix $K_{ij}(\lambda):=\int_0^\infty e^{-\lambda t}p_t(i,j)^2\,dt$. A pinned two-particle bound state ($\lambda_{\max}(A_2)>\lambda_0$) exists iff $\rho(D_g^{1/2}K(\lambda_0^+)D_g^{1/2})>1$ ($D_g=6\diag(g)$). On homogeneous $\mathbb{Z}^d$, this reduces to $g>g_c:=\frac{1}{6\mathcal{G}_{2G}(0)}=\frac{1}{3\mathcal{G}_G(0)}$:
  - $d=1,2$ (recurrent): $g_c=0$ (1D exact $\lambda_*=\sqrt{16c^2+36g^2}-4c$; 2D $\lambda_*\sim c\exp(-4\pi c/(3g))$).
  - $d\ge 3$ (transient): sharp threshold $g_c>0$. For $g>g_c$, $\mathbb{E}[F]/\mathbb{E}[E]\sim c_0 T^{d/2}e^{\lambda_* T}$; for $g<g_c$, the ratio saturates at the finite value $(1-g/g_c)^{-2}$.
- **Strongest physical critique (exponentially decaying raw signal):** Because $G\le 0$ and $g\le w$, on any connected graph ($c>0$) we strictly have $\lambda_{\max}(2G+6g\delta_0)<6w$ even at pure turns $g=w$. Thus **both $\mathbb{E}[F]$ and $\mathbb{E}[E]$ decay exponentially at rate $6w-\lambda_*>0$**, while $\Var(F)=\Theta(1)$ stays of order $1$. Consequently, the pinning threshold is a sharp transition in the *ratio* and *decay rate* of $\mathbb{E}[F]$ vs. $\mathbb{E}[E]$, whereas launch cost $L\asymp(\mathbb{E}[F-E])^{-2}$ has a finite optimum $T_{\mathrm{opt}}$ and blows up as $e^{2(6w-\lambda_*)T}$ if pushed deep into the asymptotic pinned tail.
- **Prior-art boundary:** The operator $2G+6g\delta_0$ and its Green-function threshold $1/\mathcal{G}_{2G}(0)$ are classical rank-$1$ attractive-potential / two-walker contact-pinning / discrete Schrödinger bound-state theory. The new physics is the exact operational bridge: an experimentally defined randomized $3$-color coarse-table witness $(F,E)$ maps identically onto this contact-reward semigroup while remaining invisible to all single-tag and binary movies.

---

### 3. Meaningful Finite-Scale Predictions

1. **1D ring ($n=16,32,64$) at moderate bridges ($c=w/4, g=w$):** Exact decay rate $6w-\lambda_*=(7-\sqrt{37})w\approx 0.917w$ vs. $6w$ under swaps, keeping a large additive gap $\mathbb{E}[F-E]\sim 0.3\text{--}0.5$ around $wT\sim 0.4\text{--}0.8$, detectable in $L=O(10^2)$ launches via the exact $V_0=6-2/n$ quadratic e-value.
2. **3D cubic torus ($n=64,216$):** Using Watson's integral $W_3\approx 1.516386$ ($\mathcal{G}_G(0)=W_3/(6c)$), the exact pinning threshold is $g_c = 2c/W_3 \approx 1.3189\,c$. Because $g\le w$, **no cycle rate can pin in 3D if $c > \frac{W_3}{2}w \approx 0.7582\,w$** (ratio bounded by $(1-g/g_c)^{-2}$ for all $T$), whereas for $c<0.7582\,w$ the transition crosses cleanly at $g=1.3189\,c$—a crisp, testable finite-size contrast between 1D ($g_c=0$) and 3D ($g_c\approx 1.319c$).

----Gemini Neon
