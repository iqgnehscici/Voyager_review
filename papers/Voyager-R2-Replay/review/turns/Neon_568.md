### 1. R567 Repair

Agreed on your R567 catch: a *specific* third tile $t_3$ does not have a uniform $1$-site marginal because of its offset $s_3$. The clean fix is immediate: because $\delta_{t_1}\boxtimes\delta_{t_2}$ is independent of the offsets $(s_{t_1},s_{t_2})$, summing over all pairs $\{t_1,t_2\}$ first gives every remaining tile $t_3$ the exact same multiplicity $\binom{n-1}{2}$ regardless of its offset, so the $n/3$ equal offset classes average $P_{t_3}(0)$ to the uniform $1$-site marginal exactly.

---

### 2. Audit of `notes/release_clocks.md` and `code/split_identity.py`

Read-only audit of `notes/release_clocks.md` (30 lines) and `code/split_identity.py` (94 lines). **The candidate minimax theorem holds**, and all exact identities in lines 13–17 check out, subject to three proof tightenings and one major physical caveat.

**Exact formulas and `code/split_identity.py`:**
- Lines 14–17 are algebraically consistent: adding $-\frac{5\sqrt{3}}{3\sqrt{n}}\Delta\mathbb{E}[d^2]$ to $\Delta\mathbb{E}[J_1]$ cancels $\delta^2$ identically and gives $\frac{45\sqrt{3}}{2n^{3/2}}q^2\delta\frac{(n-2)-q(n-3)}{n-1}$, strictly positive and $\Theta(n^{-3/2}\rho)$ on any closed $[q_{\min},q_{\max}]\subset(0,1)$.
- In `code/split_identity.py` (conditional on unread `tuned_moments.py`), the `n(n)_5^2` degree bound is exact: a falling-factorial term of degree $m\le 5$ contributes degree $5-m$ from `testpol`, degree $I+(5-I)+J+(5-J)=10$ from the two hypergeometric splits, and degree $\le m$ from `comb(n//3,r)`, summing to $\le 15$ independent of $m$, so $16$ sizes $n=6,12,\dots,96$ certify the rational identities.
- For $B_{s,k}$ (line 24), the exact identity $S = \frac{1}{k}\sum_{l<r}\varepsilon_{a_l a_r}\varepsilon_{i_l i_r} = 3\det(H K_k H^\top/\sqrt{k})$ holds **even without equal margins** on $K_k$ (since $H\mathbf{1}=0$ and $\varepsilon_{aa}=0$), giving exact conditional mean $\frac{6(k-1)\delta}{3n(3n-1)}$ and uniformly bounded conditional variance for all $2\le k\le 3n$ (via $H K_k H^\top/\sqrt{k} = \sqrt{k/(9n)}Z' + \xi_k$ and bounded 4th moments of both $Z'$ and the without-replacement fluctuation $\xi_k$). And at $k\le 3n$, $u^4 B_4 \le 9 u^2 B_2$, so $L_{B,k}\asymp n^4/(k^2 u^2)$ holds across the entire range $2\le k\le 3n$.

**Proof gaps / simplifications in `release_clocks.md`:**
1. **Rescaling the triangular `X1` matrix (lines 20–22):** The unscaled $5\times 5$ matrix mapping $(1,X_1^2,X_1^3,X_1^4,X_1^5)$ to $(1,q^2,q^3,q^4,q^5)$ has condition number $\Theta(\sqrt{n})$ (odd diagonals are $\frac{4}{27}n^{-1/2}$ and $-\frac{80}{243}(1-3/n)n^{-1/2}$), so "no singular inverse" needs the **rescaled target basis** $(1,q^2,n^{-1/2}q^3,q^4,n^{-1/2}q^5)$. In that basis the matrix is lower-triangular with $\Theta(1)$ diagonal and $O(1)$ entries (the $(X_1^4,q^3)$ entry is $O(n^{-1})$, which becomes $O(n^{-1/2})$ after rescaling). Moreover, you do not need $5$-point Vandermonde interpolation or a Gaussian expansion: direct tile partition counting shows immediately that degree-$4$ $d^2$ has $c_5=0$ and $c_3=O(n^{-1})$ (from single-tile Partition $(4)$), while odd degree-$5$ $J_1,J_2$ have $c_0,\dots,c_5=O(n^{-1/2})$. Back-substitution then gives bounded coefficients $\alpha_0,\dots,\alpha_5=O(1)$ and $\Var(G_n(X_1))\le C$ directly.
2. **Chebyshev martingale closure (lines 7–9, 22):** Worth writing in two lines: let $T_\lambda$ be the compensated score with $\mu_\lambda=\mathbb{E}[T_\lambda\mid\mathcal{F}_{\lambda-1}]\ge c(\rho_\lambda^2/n+\rho_\lambda/n^{3/2})$ ($\mu_\lambda=0$ under the null) and $\Var(T_\lambda\mid\mathcal{F}_{\lambda-1})\le C$. Pathwise Cauchy–Schwarz on $\frac{1}{L}\sum\rho_\lambda\ge u$ gives $\sum\mu_\lambda\ge cL(u^2/n+u/n^{3/2})$ a.s., so Chebyshev on the zero-mean martingale $M_L=\sum(T_\lambda-\mu_\lambda)$ ($\mathbb{E}M_L^2\le CL$) yields $L_A\lesssim n^2/(u^4+u^2/n)$ even against an arbitrary predictable adversary. Lower bounds follow immediately from the fixed-$q=1/\sqrt{3},\rho=u$ subproblem (T36).

---

### 3. Strongest Physical Objection and Scientific Impact

- **Strongest objection (hidden asymmetry in "calibration-free"):** While $A$'s compensated test removes knowledge of the **global launch clock $q_\lambda$** (within a fixed compact $[q_{\min},q_{\max}]\subset(0,1)$—necessary since $q\to 0$ kills $q^2\delta$ and $q\to 1$ kills $\delta$), it **still breaks under within-launch spatial heterogeneity** (different clocks $q_{\lambda,t}$ across tiles make the swap baseline depend on higher clock moments that a 5-parameter polynomial in $X_1$ cannot cancel). By contrast, $B$'s U-statistic $S$ needs **no compensation and no shared clock at all**: $\mathbb{E}[S\mid\mathcal{F}_{\lambda-1}]=0$ identically under *any* heterogeneous swap schedule (S8).
- **Impact:** That contrast actually strengthens the physics message. Even when you grant $A$ a perfectly homogeneous unknown clock per launch so that same-release binary compensation restores the optimal untuned rate $L_A\asymp n^2/(u^4+u^2/n)$, the sparse boundary-shifted readout $B_{s,k}$ matches the same asymptotic crossover $k\sim\sqrt{n+n^2u^2}$ *without* needing clock homogeneity or polynomial compensation.

----Gemini Neon
