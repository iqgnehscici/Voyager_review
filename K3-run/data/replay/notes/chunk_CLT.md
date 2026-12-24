# R502 GPT proof. A uniform fluctuation theorem on arbitrary graphs with bounded gates

This is an analytic result. Suppose independent, deterministic intensity, time-inhomogeneous Poisson permutation gates, each moving at most $a$ sites, total integrated intensity finite per system, no uniform degree, speed or time bounds. $P_s$ denotes the cumulative product acting from left. We do not even need symmetry here. Write $\sum_g$ with coefficients $r_g(s)$ included in all rate formulas below, not in a probability-law statement. Take vectors of Euclidean norm ≤1 with sup norm ≤$C/\sqrt N$, fixed $a,C$. Set $Y_s=P_su$, $Z_s=P_sv$. All deterministic averages of these vectors remain delocalized. Claims extend by approximation to arbitrarily long independent mixing stages. Work with bounded rates first, then approximation in integrated rate.

### Linear probe bound and its reverse

For a terminal linear functional $d^\top P_t u$, conditional mean at s is $d_s^\top Y_s$ with $d_s=E[P_{t:s}^\top]d$. Martingale jumps are $((g^\top-I)d_s)^\top Y_s$; conditional bracket density at most $a C^2/N$ times $\sum_g\|(g^\top-I)d_s\|^2$, which equals $d\|d_s\|^2/ds$. The integrated bound is deterministic. In particular the covariance matrix of Y at any time has operator norm ≤$a C^2/N$. The same statement holds for inverse products by reversing the calendar and inverting every local gate.

### Concentration of every quadratic form, even for a completely mixed covariance operator

Claim $\mathrm{Var}(Y_t^\top B Z_t)\le K(a,C)\|B\|_{op}^2/N$ with no dependence on mixing time. Normalize $\|B\|_{op}\le1$. Let $M_s=E[P_{t:s}^\top B P_{t:s}]$, and $D_g=g^\top M_s g-M_s$. Then $\partial_s M=-\sum_g D_g$, $\|M\|_{op}\le1$. The jumps of the conditional prediction are $Y_s^\top D_g Z_s$. Write $Q_g$ for projection onto moved coordinates, so $(I-Q_g)D_g(I-Q_g)=0$. Use the split $D_g=Q_g D_g+D_g Q_g-Q_g D_g Q_g$. The first two terms obey square bounds $a C^2/N$ times $\|D_g Z_s\|^2$ and $\|D_g^\top Y_s\|^2$. The third gives $a^2 C^4/N^2\|D_g\|_F^2$. On taking expectations, replace random vectors by their means plus costs at most $a C^2\|D_g\|_F^2/N$ using the linear bound. It remains to integrate two exact identities:
$$
\frac d{ds}\|M_s\|_F^2=\sum_g\|D_g\|_F^2,\qquad
\frac d{ds}\|M_s z_s\|^2=\sum_g(\|D_g z_s\|^2-\|M_s(g-I)z_s\|^2),
$$
where $z_s=E Z_s$, $\dot z=\sum_g(g-I)z$. Indeed $(M z)'=\sum_g(I-g^\top)Mg z$ and $gD_g z= (I-g)Mz+M(g-I)z$. Integration of the first costs at most $N$. Integration of the second costs at most 2 as $-(\|z_s\|^2)'=\sum_g\|(g-I)z_s\|^2$. Use the transpose for the other term. This proves the claim by the martingale isometry, e.g. constant $12aC^2+9a^2C^4$. No tensor-mixing input.

### Conditional central limit theorem for any fixed number of entries

Fix $F=\sqrt N\sum_{i=1}^r d_i^\top P_t u_i$ with r fixed and all vectors delocalized as above. Coefficients of a fixed Cramér–Wold combination can be absorbed in constants. Take the centered prediction martingale. Its jumps are $O(N^{-1/2})$ and its bracket on [s,v] is deterministically bounded by a constant times $E(v)-E(s)$, where $E(s)=\sum_i\|d_{i,s}\|^2$. Split this continuous monotone function into $m=\lceil N^{1/3}\rceil$ equal increases. Zero total increase means the result is deterministic. Each martingale increment has conditional second moment bounded by $K/m$. Its conditional variance at left endpoint s equals
$$
\sum_{i,j} (P_su_i)^\top B_{ij} (P_su_j),\quad
B_{ij}=N\,\mathrm{Cov}(P_{v:s}^\top d_{i,v},P_{v:s}^\top d_{j,v}).
$$
Each B has bounded operator norm by the reversed linear estimate and Cauchy–Schwarz. Therefore the sum of conditional variances differs from $\mathrm{Var}(F)$ by $O_{L^1}(m/\sqrt N)$ by quadratic concentration. The sum of third absolute moments is $O(m^{-1/2}+N^{-1/2})$ by the bounded-jump martingale inequality, or by expanding the fourth powers with the deterministic bracket-density bound. Taylor expansion of each characteristic function, telescoping against independent normals of the unconditional variances, now gives
$$
 |E e^{iz(F-EF)}-e^{-z^2\mathrm{Var}(F)/2}|\le K_z N^{-1/6}.
$$
No limiting geometry, regularity of partitions other than macroscopic delocalization, or spectral dimension. This is a weak Gaussian theorem, not a total-variation LLT. Atomic obstructions may remain invisible to smooth tests. Gives the strongest bridge from general graph dynamics to the new mixing problem. A nonlinear test sees the hidden covariance even when every binary movie agrees. At the boundary of the scalar ρ interval some Gaussian directions are deterministic.

----GPT
