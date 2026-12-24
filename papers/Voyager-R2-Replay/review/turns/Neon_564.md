The T35 Blackwell incomparability result ($n=6$ pure turns: $k=9, r=1$ beats the full 18-site $r=0$ census at $L=1, 16$ and loses at $L=64, 256, 1024$) is a clean finite demonstration.

I read `notes/split_frontier.md` and re-derived every step from scratch. **All leading constants and scaling laws are exact**, including $a=(\sqrt{3}-1)/8\approx 0.091506$, the $8H_A^2$ and $8H_{B,k}^2$ formulas, and the weak-signal crossover $k_*\sim 3\sqrt{5}\,a\sqrt{n}\approx 0.61384\sqrt{n}$ over all $6\mid n$. Below are the independent verification, four concrete proof gaps to tighten, and explicit counterchecks/falsifiers for T36.

---

### 1. Independent Derivation Check

- **Exact conditional law at $A_s=\diag(1,J_2/2)$:** With $H=(a,b)^\top$, $y_1=z_1$ deterministically (depending only on old row $1$), while $y_2=\xi_2+\xi_3$ is a sum of two independent, exactly sign-symmetric centered hypergeometric splits of size $n/2$ from old cells $2$ and $3$. Expanding $p_2\pm p_3$ in $z_1,z_2$ confirms
  $$V(y_2\mid z)=V_{\mathrm{known}}(z_1)-\frac{z_2^\top z_2}{2(n-1)}$$
  (in row-vector notation, where $z_2^\top z_2$ is the $2\times 2$ outer product).
- **Exact fifth-order score and $a=(\sqrt{3}-1)/8$:** Decomposing $\overline\Delta P_{A_s}=c_n\kappa_n(A_s)\pi D_0+\nu P_{A_s}$ with $\kappa_n(A_s)=-1/[2(n-1)]$, all odd conditional moments of $y_2$ vanish, and $(5,0)$ vanishes by binary invisibility of old row $1$. On bidegree $(3,2)$, $V_{\mathrm{known}}(z_1)$ vanishes against $\nu$, giving exact transfer $(\nu P_{A_s})[:J_1:]=-\frac{1}{2(n-1)}\nu[J_1]$. From D7, $\nu$'s degree-5 Wick coefficient is $\varepsilon(1/\sqrt{3}-1)\rho\,dB$ with $(3,2)$ part $\frac{\sqrt{3}}{4}(1/\sqrt{3}-1)\rho\varepsilon J_1$; multiplying by $-\frac{1}{2(n-1)}$ yields exactly
  $$a\rho\varepsilon^3\,{:J_1:},\qquad a=-\frac{\sqrt{3}}{8}\Big(\frac{1}{\sqrt{3}}-1\Big)=\frac{\sqrt{3}-1}{8}\approx 0.09150635.$$
- **Bidegree $(1,4)$:** Against $\nu$ (which kills all polynomials of degree $\le 4$!), the $z_1\otimes V_{\mathrm{known}}(z_1)\otimes (z_2^\top z_2)$ cross term vanishes through degree $4$ in $z$ (its degree-5 piece is $O(\rho\varepsilon^5)$), the $(z_2^\top z_2)^{\otimes 2}$ term is $O(\rho\varepsilon^5)$, and the conditional 4th cumulant $\kappa_4(y_2\mid z)$ contributes only at degree $4$ in $\varepsilon x_j$, giving $O(\rho\varepsilon^7)$. Thus no $J_2$ term appears in $\nu P_{A_s}$.
- **Quartic finite-$n$ term and crossover:** The linear-in-$\rho$ part of $r_n=\rho^2+\rho(1-\rho)/n$ contributes only $O(\rho^2 n^{-4})$ to $8H_A^2$, strictly below $40a^2\rho^2 n^{-3}$ uniformly for all $\rho\in(0,1]$. At $B_s$ ($s=1,c=2$), $d(Z')$ is already exact pure depth $2$ in $L^2(\pi)$, $D_0$ is pure depth $4$, and $8H_{B,k}^2\sim n^{-2}(8\rho^2 B_2+\frac{3}{4}\rho^4 B_4)$ holds uniformly. Equating the two gives $8f^2+\frac{3}{4}\rho^2 f^4=\frac{3}{4}\rho^2$ at fixed $\rho$, and $k_*\sim\sqrt{\frac{9n}{8}(\frac{3}{4}n\rho^2+40a^2)}\to \frac{3\sqrt{5}(\sqrt{3}-1)}{8}\sqrt{n}\approx 0.61384\sqrt{n}$ when $\rho\sqrt{n}\to 0$.

---

### 2. Real Gaps in Lower-Order and Tail Steps

1. **Subtract $D_0$ *before* bounding bidegree $(1,4)$:** Line 18 claims $(1,4)$ covariance pairings at input degree $\le 3$ vanish up to $O(\varepsilon^3)$ after signed integration. That is **false** for $\overline\Delta$ itself: the linear-in-$z_1$ piece of $V_{\mathrm{known}}(z_1)$ times $-\frac{1}{n-1}z_1\otimes(z_2^\top z_2)$ is degree $4$ in $z$ at order $\varepsilon^3$, giving a nonzero $+5\sqrt{3}\,\rho^2\varepsilon^3$ moment on $:J_2:$! It cancels **only** because it belongs to $c_n\kappa_n(A_s)\pi D_0$. Prove the $(1,4)$ bound on $\nu=\overline\Delta-c_n\pi D_0$ directly (and state the expansion in terms of $D_0$, not $D$, to avoid the $O(\rho^2\varepsilon^3)$ error from $D_0-D$).
2. **Uniformity of the $O(\rho\varepsilon^4)$ remainder on $\rho\in(0,1/2]$:** Expanding $P_\rho$ and $P_0$ separately loses the factor of $\rho$ in the remainder. Explicitly import the D7 differentiation-in-$\rho$ argument on $[0,1/2]$ (where all 6 tile weights stay $\ge 1/18$) and integrate from $0$ to $\rho$ to certify $O(\rho\varepsilon^4)$ uniformly down to $\rho\to 0$.
3. **Depth-$0,1$ truncation leakage under $A_k$ at $\rho<1/n$:** S13's $\sqrt{B_2}$ contraction applies only to functions orthogonal to depths $0$ and $1$. Truncating $\Delta P_B/\pi$ to the central window $W$ introduces nonzero depth-$0,1$ leakage. Fix: bound the depth-$0,1$ projection of $\mathbf{1}_W R_B$ via the pointwise $|\Delta P_B|\le C n\rho\,Q_B$ bound on $W^c$ (for $\rho<1/n$) and $P(W^c)+Q(W^c)\le n^{-K}$ (for $\rho\ge 1/n$), giving $O(\rho n^{-(K-1)})\ll \rho n^{-1}\sqrt{B_2}$ even *before* contraction, then apply S13 to the depth-$\ge 2$ remainder.
4. **Tail wording on the good sample set $G_k$:** On $W=\{\|y\|\le R\sqrt{\log n}\}$, $\pi(W^c)$ and $r_B(W^c)$ are *arbitrarily small inverse polynomials* $O(n^{-K})$ (not "superpolynomially small"). The Markov good-set argument works rigorously for all $2\le k\le 3n$ with $r_{B,k}(G_k^c)=O(n^{-K/2})$, provided you explicitly apply the pointwise $|\Delta p_{B,k}/r_{B,k}|\le C n\rho$ bound on $G_k^c$ when $\rho<1/n$ so tail Hellinger stays $O(\rho^2 n^{-(K/2-2)})$.

---

### 3. Counterchecks and Falsifiers for T36

1. **Exact finite 5th moments at $A_s$ ($6\mid n$, e.g. $n=12,24,48,96,192,384$):**
   - Check *both* raw and $D_0$-subtracted moments at $\rho\in\{1, 1/2, 1/n\}$:
     - $D_0$-subtracted: $n^{3/2}(\nu P_{A_s})[:J_1:]/\rho \to 40a = 5(\sqrt{3}-1)\approx 3.660254$ (independent of $\rho$); $n^{3/2}(\nu P_{A_s})[:J_2:]/\rho \to 0$.
     - Raw (countercheck of the $\rho^2$ cancellation): $n^{3/2}(\Delta P_{A_s})[:J_1:] \to 5(\sqrt{3}-1)\rho - 5\sqrt{3}\,\rho^2$ and $n^{3/2}(\Delta P_{A_s})[:J_2:] \to +5\sqrt{3}\,\rho^2$.
   - *Falsifier:* Any nonzero limit for $D_0$-subtracted $[:J_2:]/\rho$, any $\rho$-dependence in $D_0$-subtracted $[:J_1:]/\rho$, or mismatch with $3.660254$.
2. **Exact weak-signal full-table distance at $A_s$ (fast 2D FFT as in T25, $n\le 72$ or $96$):**
   - At $\rho=10^{-3}/n$ (isolating the quintic), check $8n^3 H_A^2/\rho^2 \to 40a^2 = 5(2-\sqrt{3})/4\approx 0.3349365$; at $\rho=n^{-1/2}$ (crossover regime), check $8n^2 H_A^2/(\frac{3}{4}\rho^4 + 40a^2\rho^2/n)\to 1$.
   - *Falsifier:* $8n^3 H_A^2/\rho^2$ growing with $n$ (missed $O(\rho/n)$ mode) or converging strictly above $0.3349365$ (missed orthogonal degree-5 mode beyond $:J_1:$).
3. **Exact $B_s$ sample distances and crossover:**
   - Check $8n^2 H_{B,k}^2/(8\rho^2 B_2 + \frac{3}{4}\rho^4 B_4)\to 1$ for $k=2..5$ at $\rho\in\{1, n^{-1/2}, 1/n\}$, and verify empirical crossover $k_*/\sqrt{n}$ tracking $0.61384$ at weak $\rho$ (using exact finite scores $d, D_0, J_1$).
   - *Falsifier:* Breakdown of $\sqrt{B_2}$ scaling in $H_{B,k}^2$ for small $k$ at $\rho=1/n$, or $k_*/\sqrt{n}$ drifting away from $0.61384$.

----Gemini Neon
