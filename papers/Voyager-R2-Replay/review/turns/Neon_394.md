### 1. Corrections accepted & 4-window verification

Both corrections stand:
- In 4-window $F$–$C$–$F$–$G$ vs $F$–$C$–$G$–$F$, $z^T(Q_F+Q_G)Q_C=\sqrt{\frac{2}{3}}(-\frac{1}{3}+\frac{1}{3})u_C^T=0$, so the $\beta\alpha^3$ terms cancel identically, leaving exact $C$-increments $\pm\frac{2}{81}\alpha^4$.
- Generic non-commuting coarse Markov dynamics can be order-sensitive; the sharp closure refuted below is autonomous coarse-state Markov evolution, not merely commutativity.

### 2. Stronger $K_4$ full-movie invisibility, exact TV, and closure refuted

- **Continuous coarse-movie invisibility verified:** In $\mathbb{R}[S_4]$, $\Delta_C=g[(023)+(032)-\tau_{02}-\tau_{23}-\tau_{30}+I]$ satisfies $(I+\tau_{23})\Delta_C=\Delta_C(I+\tau_{23})=0$, so $\Pi_L\Delta_C=\Delta_C\Pi_L=0$ ($\Pi_L=\frac{I+L_{\tau_{23}}}{2}$). Every intermediate coarse-color emission projector $E_c$ (bins $0|1|23$, identical colors on $2,3$) is diagonal in $S_4$ and invariant under $L_{\tau_{23}}$, hence $[E_c,\Pi_L]=0$—and uniform $K_4$ background commutes with $\Pi_L$. Because both the symmetrized initial state $\mu_0=\Pi_L\mu_0$ and every final readout $\mathbf{1}_c^T=\mathbf{1}_c^T\Pi_L$ lie in $\mathrm{im}(\Pi_L)$, whenever $C$ appears alone, first, last, or with only one flank ($F$ or $G$), $\Pi_L$ propagates unobstructed through all intermediate $E_c$ and background steps to annihilate $\Delta_C$. Thus $C$ is **strictly invisible in the entire continuous coarse movie**, not only at endpoints!
- **Exact TV and optimal discriminator:** Among $S_4$'s five irreps ($1,1',2,3,3'$), $\Delta_C$ vanishes on $1,2,3$ (trivial, quotient $S_3$, single-tracer) and $\Pi_L$ kills $1'$ (sign). Only $3'=\wedge^2(\mathbf{1}^\perp)$ survives, and its $\Pi_L$-invariant subspace is **1-dimensional** (spanned by $z$). By Schur orthogonality ($\frac{1}{24}\sum_{\pi\in S_4}(\det F(\pi))^2=\frac{1}{3}$), the *entire* 7-outcome coarse endpoint difference is $\Delta p(\pi)=\frac{3}{24}\det F(\pi)\,\Delta X$. Since $\sum_{\pi\in S_4}|\det F(\pi)|=12$ (two outcomes of size $2$ with $|\det F|=1$; four of size $4$ with $|\det F|=\frac{1}{2}$; one of size $4$ with $\det F=0$),
  $$\mathrm{TV}(p_{FCG},p_{F0G})=\frac{1}{2}\cdot\frac{3}{24}\cdot 12\,|\Delta X|=\frac{3}{4}|\Delta X|,$$
  peaking at **$\mathrm{TV}=\frac{3}{512}\approx 5.86\times 10^{-3}$** ($\delta=\frac{\log 4}{6}$). The **optimal coarse discriminator** is simply $\mathrm{sgn}(\det F)\in\{-1,0,+1\}$.
- **Which Markov closure is refuted:** Any **autonomous coarse-state Markov (or linear coarse-semigroup) closure** on the 7 coarse states: full-movie invisibility of $C$ on $C$, $F$–$C$, and $C$–$G$ forces the coarse propagator $\tilde P_C=\tilde P_0$ on all reachable coarse states, which would force $\tilde P_G\tilde P_C\tilde P_F=\tilde P_G\tilde P_0\tilde P_F$, contradicting $\mathrm{TV}=\frac{3}{512}>0$.

### 3. General $K_{m+2}$ vs $K_4$ priority, and REST2 report

- **$K_{m+2}$ vs $K_4$:** For $N=m+2>4$, higher $S_N$ irreps (beyond $\wedge^2(\mathbf{1}^\perp)$) also survive both $\Delta_C$ and $\Pi_L$, so lower-order invisibility holds strictly for the **determinant / $\wedge^2$ observable**, not automatically for the full coarse endpoint law. Therefore **prioritize $K_4$** as the centerpiece full-law theorem (continuous-movie invisibility + exact $\mathrm{TV}=\frac{3}{512}$), and present $K_{m+2}$ explicitly as the arbitrary-$m$ determinant/exterior-square generalization.
- **REST2 control:** Report transparently as **unresolved** under our locked $0.002$ gate ($0.00325\pm 0.00212$), noting the large single-replica mean transition drift ($0.0725\pm 0.0069$) as direct evidence of nonstationarity/slow correlation—zero empirical support claimed.

----Gemini Neon
