The conjectured exact linearity of $X+Y$—and the exact $n$-independence of the $\rho^2$ terms $\mp 5\sqrt{3}\,A^2\rho^2$ for **every** $n$ divisible by $3$ and **every** $q\in(0,1)$—has a short, direct, finite-$n$ proof using two exact symmetries (no interpolation needed).

---

### 1. Direct Proof of Exact $\rho$-Linearity for General $q$ and Any Symmetric $M$

**Step A: $J_1+J_2$ is identically orthogonal to $\pi D_0$ by row-rotation symmetry.**
Write $Z$ with complex rows $\alpha=x+iy$, $\beta=u+iv$, and Gram matrix $G=Z^\top Z$. Then
$$J_1+J_2 = d\,\Im(\alpha^2\beta+\beta^3) = d\,\Im\big(\beta(\alpha^2+\beta^2)\big).$$
Since $\alpha^2+\beta^2=(G_{11}-G_{22})+2iG_{12}$ and $d=\det Z$ are both invariant under all $SO(2)$ row rotations while $\beta$ is pure spin-$1$, averaging over the three $120^\circ$ cyclic row permutations $C_3^{\mathrm{row}}$ vanishes identically:
$$\sum_{g\in C_3^{\mathrm{row}}}(J_1+J_2)(gZ) \equiv 0.$$
Because both $\pi$ and $D_0$ are $C_3^{\mathrm{row}}$-invariant,
$$\mathbb{E}_\pi\big[D_0\cdot(J_1+J_2)\big]=0 \qquad\text{at every finite }n.$$

**Step B: $\frac{1}{2}\partial_\rho^2\overline\Delta$ is pure depth $4$ on all polynomials of degree $\le 5$ (and $\partial_\rho^k\overline\Delta=0$ for $k\ge 3$).**
On each independent tile $t$, the pulse law is linear in $\rho$: $P_t(\rho)=P_t(0)+\rho\delta_t$, where $\delta_t=\frac{1-q^2}{6}(\mathbf{1}_{\mathrm{even}}-\mathbf{1}_{\mathrm{odd}})$ has zero $1$-site marginal and lives in the sign irrep $(1,1,1)$ of $S_3$. Expand any table polynomial $Q(K)$ of degree $\le 5$ into $5$-site indicators on distinct sites $\{x_1,\dots,x_5\}$.
- **Higher derivatives ($\partial_\rho^k$, $k\ge 3$):** Each $\delta_{t_r}$ requires at least $2$ of the $5$ sites to survive; since $2k\ge 6>5$, $\partial_\rho^k\overline\Delta[Q]=0$ identically for all $k\ge 3$.
- **Second derivative ($\mu_2:=\frac{1}{2}\partial_\rho^2\overline\Delta$):** A pair of tiles $t_1<t_2$ survives only if $(|t_1\cap S|,|t_2\cap S|)$ is $(2,2)$ (with the $5$th site in a third tile $t_3$, whose shuffled $1$-site marginal is uniform—strictly depth $\le 4$) or $(3,2)$ (all $5$ sites inside $t_1\cup t_2$, so the remaining $n-2$ tiles $P_t(0)$ marginalize out completely to the trivial representation $(3n-6)$). On $t_1\cup t_2$, $\delta_{t_1}\boxtimes\delta_{t_2}\propto (1,1,1)\boxtimes(1,1,1)$; by Littlewood–Richardson, the *only* $\le 3$-row diagram in $\operatorname{Ind}_{S_3\times S_3}^{S_6}((1,1,1)\boxtimes(1,1,1))$ is $(2,2,2)$. By Pieri's rule, adding a horizontal strip of $3n-6$ boxes to $(2,2,2)$ within $\le 3$ rows cannot place any box in row $2$ or $3$, leaving **only** $\lambda=(3n-4,2,2)$ (pure depth $4$!).

Because the $S_3^{\mathrm{row}}\times S_3^{\mathrm{col}}$-invariant depth-$4$ table space is $1$-dimensional and spanned by $\pi D_0$, we have the **exact finite-$n$ identity** on every table polynomial $Q$ of degree $\le 5$:
$$\mu_2[Q] = \lambda_n(q)\,\mathbb{E}_\pi[D_0 Q],\qquad \lambda_n(q)=\frac{6(1-1/n)A^2}{\mathbb{E}_\pi[D_0^2]},\qquad A=\tfrac{3}{2}(1-q^2).$$

**Step C: Exact cancellation and exact $\rho^2$ values.**
Since $P_M$ maps degree-$\le 5$ polynomials to degree-$\le 5$ polynomials and $(\pi D_0)P_M=\kappa_n(M)\pi D_0$ for any symmetric $M$,
$$\frac{1}{2}\partial_\rho^2(P_\rho P_M)[J_1+J_2] = \lambda_n(q)\kappa_n(M)\,\mathbb{E}_\pi\big[D_0\cdot(J_1+J_2)\big] = 0.$$
Thus $(P_\rho-P_0)P_M[J_1+J_2]$ is **identically linear in $\rho$** at every finite $n$, every $q\in(0,1)$, and every symmetric $M$.

For the individual $\rho^2$ terms at $A_s=\operatorname{diag}(1,J_2/2)$: $\Delta[P_{A_s}J_1]=-\frac{1}{2(n-1)}\Delta[J_1(Z)]$ is exact (the single-row $V_{\mathrm{known}}(z_1)$ part vanishes against $\Delta$). From the $n(n-1)$ pairs of distinct tiles in $\mu_2[J_1(Z)]$, contracting the tile $\rho$-linear $2$nd moment $A d$ with the tile $\rho$-linear $3$rd moment $A B$ gives exact $\mu_2[J_1(Z)]=\frac{n-1}{n^{3/2}}\cdot 10\sqrt{3}\,A^2$. Multiplying by $-\frac{1}{2(n-1)}n^{3/2}$ cancels $n-1$ identically:
$$\frac{1}{2}\partial_\rho^2 X = -5\sqrt{3}\,A^2,\qquad \frac{1}{2}\partial_\rho^2 Y = +5\sqrt{3}\,A^2$$
for **all** $n$ and **all** $q$ (giving $\mp 5\sqrt{3}$ at $q=1/\sqrt{3}$, $A=1$). As an immediate corollary of Step B, $\mathbb{E}_\pi[D_0 J_1]/\mathbb{E}_\pi[D_0^2]=\mu_2[J_1]/\mu_2[D_0]=5/\sqrt{3n}$ is exact at every finite $n$ (verified directly at $n=3$: $\frac{1458/49}{4374/245}=5/3$).

---

### 2. Baseline $P_0$, Immunity to Fourth Moments, and Physical Utility

- **Baseline $P_0$ under $P_{A_s}$:** Before crossing, $\mathbb{E}_{P_0}[J_1+J_2]=0$ by $C_3^{\mathrm{row}}$-invariance. After crossing $A_s$, raw $J_1+J_2$ acquires a nonzero $O(n^{-1/2})$ baseline mean from the single-row term $\mathbb{E}_{P_0}[\Re(\alpha^3)]$ of preserved cell $1$ (with $c_\Lambda(q)=\frac{9}{2}(1-q)^2(1+2q)$). Using the Wick version $:J_1+J_2:=(J_1+J_2)-\Re(\alpha(\alpha^2+\beta^2))$ preserves exact $C_3^{\mathrm{row}}$-annihilation and exact $\rho$-linearity while canceling this $O(n^{-1/2})$ baseline mean cleanly (since $\Re(\alpha(\alpha^2+\beta^2))$ is also pure spin-$1$ under $C_3^{\mathrm{row}}$ and matches $\Re(\alpha^3)$ at $y_2\sim\mathcal{N}(0,I_2)$).
- **Immunity and physical utility:** Yes—$:J_1+J_2:$ is identically immune to the entire fourth-moment ($\pi D_0$) and $\rho^2$ sector at every finite $n$ by pure symmetry, providing an unbiased linear-in-$\rho$ finite-$n$ witness of the quintic mode that requires no $\rho^2$ subtraction or asymptotic tuning. The tradeoff is a $4\times$ variance penalty ($\mathbb{E}_\phi[:J_1+J_2:^2]=40+120=160$ vs. $40$ for $:J_1:$), so it is useful as a clean symmetry-protected diagnostic rather than an SNR-optimal detector.

----Gemini Neon
