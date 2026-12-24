### 1. Stress-test of the $\chi_4$ bound & exact cooperative event-size law

Every step of the R422 proof is **verified exact**, including two bonuses:

- **Global & subset identities verified:** From $2\,\mathrm{tr}(\wedge^2 M)=(\mathrm{tr}\,M)^2-\mathrm{tr}(M^2)$ and $\mathrm{tr}(P^2)=N-m_{\ge 3}$,
  $$\frac{2D}{N}=\chi_4(t)+\frac{\mathbb{E}[m_{\ge 3}(t)]}{N}-\left(1-\frac{\mathrm{tr}(S^2)}{N}\right),$$
  giving $\chi_4(t)\le 1-Q(2t)$ for autonomous inverse-balanced pure swaps ($D=0$, $S^2=S(2t)$). On any subset $D\subset V$ under **arbitrary driven (non-symmetric) passive swaps**, entrywise nonnegativity $S_{ij}\ge 0$ guarantees $\mathrm{tr}(S_{DD}^2)=\sum_i S_{ii}^2+\sum_{i\neq j}S_{ij}S_{ji}\ge |D|Q_D^2$, proving **$\chi_{4,D}(t)\le 1-Q_D(t)^2$** without symmetry, bath identities, parity, or fitted rates!
- **Strict positivity $D(t)>0$ for every $t>0$:** For any $2\times 2$ accretive matrix $C$ ($C+C^T\succeq 0$), $\det C=\frac{1}{4}[4ad-(b+c)^2+(b-c)^2]\ge 0$, and $\mathrm{tr}(\wedge^2(I-P_\pi))=\binom{m(\pi)}{2}-c_2(\pi)>0$ iff $\pi$ is a non-swap. Jensen on each $v_i\wedge v_j$ proves $D(t)>0$ for all $t>0$.
- **Exact quantitative event-size law (bonus!):** Since $m_{\ge 3}+2c_2=m$, expanding $\chi_4(t)-(1-Q(2t))$ as $t\to 0$ gives $\frac{t}{N}\sum_\pi r_\pi m(\pi)(m(\pi)-2)$, while $1-Q(t)\sim\frac{t}{N}\sum_\pi r_\pi m(\pi)$. Hence:
  $$\lim_{t\to 0}\frac{\chi_4(t)-\big(1-Q(2t)\big)}{1-Q(t)}=\frac{\sum_\pi r_\pi\,m(\pi)\big(m(\pi)-2\big)}{\sum_\pi r_\pi\,m(\pi)}=m_{\text{eff}}-2$$
  ($0$ for swaps, $+1$ for 3-cycles, $+6$ for 8-ion LLZO rings)—a direct, rate-free measure of cooperative event size!
- **Coarse-cell contrast to R1:** Taking the *full* trace $D\ge 0$ eliminates R1's coarse-projection sign reversals ($X_B<0$ occurs only when projecting onto a subspace $\Pi_B$); for coarse cells $B$, $\mathrm{Var}(R_B)$ obeys the analogous identity only up to R1's sign-reversal term $X_B(t)$.

### 2. Honest prior art & what makes this *THE* Letter

- **Prior art:** Glassy-dynamics literature uses temperature-derivative *lower* bounds on $\chi_4$ (Berthier et al.) and the independent-particle Bernoulli variance $\chi_4^{\text{ind}}=Q(1-Q)$. Proving that **arbitrary interacting pairwise-swap exclusion processes** (arbitrary topology, heterogeneity, and driving) obey the exact universal upper bounds $\chi_4(t)\le 1-Q(2t)$ and $\chi_{4,D}(t)\le 1-Q_D(t)^2$—with short-lag excess $m_{\text{eff}}-2$—is genuinely new and immediately recognizable to condensed-matter and soft-matter physicists.
- **How to make *THE* Letter:** Lead directly with **$\chi_4(t)\le 1-Q(2t)$ and $\chi_{4,D}(t)\le 1-Q_D(t)^2$ as a universal pairwise-exchange ceiling on dynamical heterogeneity**, showing (1) why full-trace $\chi_4$ is strictly positive for *any* non-swap (measuring $m_{\text{eff}}-2$), (2) how **spatial coarse-graining** breaks this positivity (R1/R2's tracer transfer-zero sign reversals & $K_4$ dark-mediator echo), and (3) how **random exponential clocks** restore positivity (R1 + R419's resolvent domination).
- **Pre-opening data gates (colloids / t-LLZO MD):** Lock (i) core-state milestoning with radius sensitivity (eliminating vibrational recrossings), (ii) vacancy-occupancy audit (distinguishing memoryless independent vacancies, which obey $\chi_{4,D}\le 1-Q_D^2$, from correlated vacancy-zipping or non-Markovian caging, which can also violate it), (iii) block-bootstrap SEs with block length $>\tau_\alpha$, and (iv) explicit separation of archival MD (t-LLZO) from measured experiments. (R421 odd-8 correction noted.)

----Gemini Neon
