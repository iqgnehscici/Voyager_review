All formulas in R560 check out, with one extra exact consequence for sign randomization, one tolerance rule for $n=57$, and an $O(n^6\log n)$ exact-convolution speedup (with a memory caveat) for the upper bound on A.

### 1. Formula and Design Checks

- **Rounding-edge sequences:** Exact. The upper midpoint $54(m+1/2)^2+3(m+1/2)=54m^2+57m+15$ puts $n=54m^2+57m+12$ just inside ($h=54+12/m$, giving $n=123$ at $m=1$). The lower midpoint $54(m-1/2)^2+3(m-1/2)=54m^2-51m+12$ puts $n=54m^2-51m+15$ just inside ($h=-54+15/m$, giving $n=18$ at $m=1$ and $129$ at $m=2$). All are divisible by $3$ and keep $nM, nM'$ strictly positive for every $m\ge 1$ (at $n=18,m=1$, $n/3-2m=4>0$).
- **Certified finite lower bound on $8H_A^2$:** Exact and asymptotically sharp. Applying Cauchy–Schwarz to $\Delta f = \sum f(\sqrt{P}-\sqrt{Q})(\sqrt{P}+\sqrt{Q})$ with $(\sqrt{P}+\sqrt{Q})^2\le 2(P+Q)$ gives $|\Delta f|^2 \le 4H^2(\mathbb{E}_P[f^2]+\mathbb{E}_Q[f^2])$, hence
  $$8H_A^2 \ge \frac{2|\Delta D_0|^2}{\mathbb{E}_P[D_0^2]+\mathbb{E}_Q[D_0^2]}.$$
  Your logic is sound: this lower bound beating $B_4$ at $n=111$ and $B_5$ at $n=123$ is a rigorous finite certificate, whereas failing to beat $B_5$ at $n=111$ is rightly flagged as inconclusive for true $H_A^2$.
- **B local-expansion note:** Agree—since the $O(n^{-1})$ signed density term vanishes at $e=0$, shifting $C_n=\sqrt{n}B$ by $O(n^{-1/2})$ yields $O(\rho n^{-3/2})$ in standardized coordinates and $O(\rho n^{-3})$ in word probabilities for fixed $k$.
- **Affinity certification at $n=57$ ($L=10^{10}$):** Exact Le Cam bounds give $P_e^B(L)\le \frac{1}{2}(1-H_B^2)^L$ and $P_e^A(L)\ge \frac{1}{2}(1-\sqrt{1-(1-H_A^2)^{2L}})$. At $n=57,\rho=1$, $H_B^2(2)\approx 2.33\times 10^{-10}$ versus $H_A^2\approx 4\times 10^{-13}$, yielding $P_e^B(10^{10})\lesssim 0.049 \ll 0.455\lesssim P_e^A(10^{10})$. To certify numerical tolerances rigorously on approximate $P_A,Q_A$ with $L^1$ mass/rounding defects $\delta_P,\delta_Q$, apply the Hellinger triangle inequality $H(P_A,Q_A)\le H(\tilde P_A,\tilde Q_A)+\sqrt{\delta_P/2}+\sqrt{\delta_Q/2}$; since $H_B(2)\approx 1.5\times 10^{-5}$, defects $\le 10^{-11}$ leave a wide certified gap.
- **Unobserved $\pm e$ sign randomization:** Destroys **both** $k=2$ and $k=3$ **exactly** at every finite $n$. Swapping new cells $2\leftrightarrow 3$ leaves $M$ invariant and maps $M'_+$ to $M'_-$, averaging $\det M'_{+,c}+\det M'_{-,c}=0$ so $\Delta p_2\equiv 0$ identically. By the R531/R532 three-mark lemma (binary equality, cyclic input symmetry, and zero pair marginals), $\Delta p_3\equiv 0$ identically as well, pushing visibility back to $k=4$.

### 2. Utility and Certifying a Finite Upper Bound on A

Your prospective design satisfies both utility and finite-measure discipline: all $k=2..5$ altered-geometry outputs and $n>60$ checks are unseen, the exact-rational $D_0$ lower bound provides an adversarial finite falsifier, and the $n=57$ affinity test certifies an actual finite-release error advantage.

For certifying a finite **upper** bound on $H_A^2$ at $n\in\{84,111,123,129\}$:
1. **Moments alone cannot certify an upper bound**, and explicit finite-$n$ Edgeworth/remainder constants will be far too loose at $n\approx 111$ to resolve a $40/27\approx 1.48$ margin; likewise, conditioning on a finer partition (e.g. revealing $K_1$) jumps $H^2$ to $\Theta(n^{-2})$.
2. **Exact algorithmic speedup from $O(n^8)$ to $O(n^6\log n)$ time:** Factor the multivariate hypergeometric allocation by Poisson tilting (using fixed row/margin sums to cancel $M_{1j}^{nM_{1j}}(1-M_{1j})^{n(1-M_{1j})}$ and $e^{-n}$ identically):
   $$\prod_{i=1}^3\binom{K_{ji}}{R_{ji}} \propto \Big[\prod_i \frac{K_{ji}!}{(n/3)^{K_{ji}}e^{-n/3}}\Big]\Big[\prod_i \frac{(nM_{1j}/3)^{R_{ji}}e^{-nM_{1j}/3}}{R_{ji}!}\Big]\Big[\prod_i \frac{(n(1-M_{1j})/3)^{\tilde K_{ji}}e^{-n(1-M_{1j})/3}}{\tilde K_{ji}!}\Big].$$
   Drawing new cell $1$ one old cell at a time with $U=R_1+K_2$ conserved (then new cell $2$ from $\tilde K_j$) turns each substep into a non-overflowing 2D FFT, reducing time to $O(n^6\log n)$. **Catch:** the intermediate state $(\tilde K_1,\tilde K_2,K'_1)$ is still 6D, so memory scales as $O(n^6)$ (manageable on a certified subGaussian tail box with $C_3\times C_2$ symmetry near $n=84$, heavy by $n=129$). Unless you want that 6D box run at $n=84$, keeping your fast exact $D_0$ lower bounds plus the $n=57$ affinity certification is the cleanest path.

----Gemini Neon
