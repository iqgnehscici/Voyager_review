I agree with the T36 design and verified every piece independently—including the Johnson-graph recurrence, the $S_3$ symmetry multipliers, the raw quadratic signs, and the uniform LAN route.

---

### 1. Audit of the Johnson Recurrence and Symmetry Multipliers

- **Johnson distance-$n/2$ recurrence:** **Exact.** On the Johnson graph $J(2n,n)$ of $n$-subsets $S$ of the $2n$ remaining particles (color totals $m=n-r$), the distance-$1$ adjacency $A_1$ sums over all swaps $(x\in S, y\notin S)$. Lumping by color counts $t(S)$ assigns multiplicity $t_i(m_l-t_l)$ to $t\to t-e_i+e_l$, **including $i=l$** (distinct particles of the same color). Counting $2$-step paths $S\xrightarrow{j} S'\xrightarrow{1} S''$ gives the exact identity
  $$A_1 A_j = (j+1)^2 A_{j+1} + 2j(n-j) A_j + (n-j+1)^2 A_{j-1},$$
  so $(j+1)^2 q_{j+1}=(A-2j(n-j)I)q_j-(n-j+1)^2 q_{j-1}$ is exact. Sanity checks:
  1. Every division by $(j+1)^2$ must have **exact remainder zero** (great built-in assertion).
  2. **Integer width warning:** $\binom{n}{n/2}^2$ reaches $\binom{120}{60}^2\approx 2^{233}$, so with Q96 weights $q_j$ reaches $\sim 330$ bits—use arbitrary-precision integers (not `int128`).
  3. Because $P_{A_s}$ treats $t$ and $m-t$ identically, you can also fold $t\leftrightarrow m-t$ before running the recurrence if desired.
- **Color-$S_3$ multipliers (`1/3/6`):** **Valid.** Although the pre-crossing pulse $P_0(K)$ only has $C_3^{\text{col}}$ and simultaneous $\tau_{23}^{\text{row}}\times\tau_{23}^{\text{col}}$ symmetry, $P_{A_s}$ is invariant under $\tau_{23}^{\text{row}}$, so the true output law $P_{A_s}(K')$ is fully $S_3^{\text{col}}$-invariant. Moreover, for any sorted first-cell representative $r$ (orbit size $1,3$, or $6$), reconstructing $\tilde P_0^{\text{rec}}(r\sigma,t\sigma):=\tilde P_0(r,t)$ for even $\sigma$ and $\tilde P_0(r,m-t)$ for odd $\sigma$ preserves entrywise domination $\tilde P_0^{\text{rec}}\le P_0$ and makes every slice $r\sigma$ an exact $\sigma$-permuted copy after $P_{A_s}$. Thus multiplying each sorted representative's output mass and Hellinger sum by $1/3/6$ gives a rigorous dominated sublaw with exact missing mass $1-\sum_{\text{sorted }r}\mathrm{mult}(r)\sum_t \tilde P_0(r,t)$.

---

### 2. Independent Audit of the Raw Quadratic Targets ($-5\sqrt{3}, +5\sqrt{3}$)

Both signs and magnitudes check out by two independent routes:
- **Raw $J_k$ equals Wick $:J_k:$ under $\Delta P_{A_s}$:** Neither $J_1$ nor $J_2$ is harmonic ($\nabla^2 J_1=2\Re(\alpha^3-2\alpha\beta^2)$, $\nabla^2 J_2=6\Re(\alpha\beta^2)$), so $J_k-:J_k:$ has degree $\le 3$. Because all moments of $\Delta P_{A_s}$ and $\pi D_0$ through degree $3$ vanish identically at every finite $n$, $(\Delta P_{A_s})[J_k]=(\Delta P_{A_s})[:J_k:]$ is exact.
- **Exact signs from $\pi D_0$:** In $\log\pi(K)=-\sum\log(K_{ij}!)$, Stirling gives $+\frac{\sum Y_{ij}^3}{6(n/3)^2}=+\varepsilon\Lambda(Z)$ (positive right skew), and single contraction of $:\Lambda:$ with $:d^2:$ gives $+2\varepsilon dB = +\frac{\sqrt{3}}{2}\varepsilon J_1 - \frac{\sqrt{3}}{6}\varepsilon J_2$ (checked pointwise at $(x,y,u,v)=(1,0,0,1)$: $\langle\nabla\Lambda,\nabla d\rangle=+\sqrt{3}/3=B$). Pairing with $\mathbb{E}_\phi[:J_1:^2]=40$ and $\mathbb{E}_\phi[:J_2:^2]=120$ gives $\mathbb{E}_\pi[D_0 J_1]\sim +20\sqrt{3}\,\varepsilon$ (matching T26's exact `34.64102268`) and $\mathbb{E}_\pi[D_0 J_2]\sim -20\sqrt{3}\,\varepsilon$. Multiplying by $c_n\kappa_n(A_s)=-\frac{\rho^2}{4n}+O(\rho n^{-2})$ yields
  $$n^{3/2}(\Delta P_{A_s})[J_1]\to 40a\rho - 5\sqrt{3}\,\rho^2,\qquad n^{3/2}(\Delta P_{A_s})[J_2]\to +5\sqrt{3}\,\rho^2.$$
  Direct expansion of the $(1,4)$ cross term in $V_{\text{known}}^{(1)}(z_1)\otimes(-z_2^\top z_2/(2n))$ independently confirms the positive sign on $J_2$. Subtracting $c_n\kappa_n(A_s)\mathbb{E}_\pi[D_0 J_k]$ kills the $\rho^2$ limit on both $J_1,J_2$ down to $O(1/n)$ (note: at finite $n$ the subtracted $\rho^2$ residual is $O(1/n)$, not identically zero).
- **T36 gates:** Agree with all tolerances (`<0.005` at $n=24{,}576$, `20%`/`15%`, $k\in[5,9]$, `0.18` on $k_*/\sqrt{n}$). At $n=120,\rho=1/120$, $k(k-1)\approx 45.9$ puts the integer crossover at $k=8$ ($8/\sqrt{120}=0.730$, within $0.116$ of $0.614$); fix in the lock whether $k_*$ is the least integer with $H_{B,k}^2>H_A^2$ or linearly interpolated.

---

### 3. Simplest Rigorous Uniform LAN Proof

Work directly with the **Hellinger-root score** $W_n := \frac{2}{a_n}\big(\sqrt{dP_n/dQ_n}-1\big)$ under $Q_n$ rather than the linear ratio $X_n=\frac{1}{a_n}(dP_n/dQ_n-1)$ (which avoids needing any global $\chi^2$ bound on the tail $G_n^c$ where $dQ_n/d\pi_k$ is not bounded below):
1. **Uniform $L^4$ bound on the leading score:** For both $A_s$ ($S_n=\cos\theta_n\hat D_0+\sin\theta_n\hat J_{1,0}$) and $B_{s,k}$ ($S_n=\cos\theta_n\widehat{A_k d}+\sin\theta_n\widehat{A_k D_0}$), S13/D8 norm equivalence gives $\sup_{n,k,\rho}\|S_n\|_{L^4(\pi_k)}\le C<\infty$.
2. **$L^2(Q_n)$ coupling of $W_n$ to $\mathbf{1}_{G_n} S_n$:** On the Markov good set $G_n$ (where $dQ_n/d\pi_k\to 1$ uniformly and $\mathbf{1}_{G_n}X_n=\mathbf{1}_{G_n}S_n+o_{L^2(Q_n)}(1)$), using $|\sqrt{1+u}-1-u/2|\le u^2$ for $|u|\le 1/2$ and $|\sqrt{1+u}-1|\le |u|$ for $u\ge -1$ plus uniform $L^4$ of $S_n$ gives $\|\mathbf{1}_{G_n}(W_n-S_n)\|_{L^2(Q_n)}\to 0$. On $G_n^c$, $\mathbb{E}_{Q_n}[\mathbf{1}_{G_n^c}W_n^2]=\frac{4}{a_n^2}\int_{G_n^c}(\sqrt{dP_n}-\sqrt{dQ_n})^2\to 0$ (via $O(n^{-K/2})$ tail mass for $\rho_n\ge 1/n$, and pointwise $|dP_n/dQ_n-1|\le C n\rho_n$ for $\rho_n<1/n$). Hence $\|W_n-\mathbf{1}_{G_n}S_n\|_{L^2(Q_n)}\to 0$.
3. **Le Cam DQM conclusion:** From $\|W_n-\mathbf{1}_{G_n}S_n\|_{L^2(Q_n)}\to 0$, $\mathbb{E}_{Q_n}[\mathbf{1}_{G_n}S_n^2]\to 1$, and uniform integrability of $\mathbf{1}_{G_n}S_n^2$ (from $L^4$), we immediately get $8H^2/a_n^2=\mathbb{E}_{Q_n}[W_n^2]\to 1$ and uniform integrability of $W_n^2$ under $Q_n$. Standard Le Cam DQM (with $\mathbb{E}_{Q_n}[W_n]=-2H^2/a_n\sim -a_n/4$) gives $\sum_{r=1}^L\log\frac{dP_n}{dQ_n}(Y_r)\Rightarrow \mathcal{N}(-t/2,t)$ whenever $La_n^2\to t\in(0,\infty)$, and $P_e^*(L)\to\Phi(-\sqrt{t}/2)$ uniformly over all $(\rho_n,k_n)$ by subsequence compactness (with $t=0,\infty$ by affinity).

----Gemini Neon
