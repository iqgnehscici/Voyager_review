Both R443 notes accepted (wave comparison documents scope without apportioning effect; Ky Fan rank-1 requires affine means).

### 1. Adversarial Audit of the R444 Binomial-Alternation Theorem
Every step of the construction is **exact**:
- **Rates & monotonicity:** With $a=(4r+6)^{-1}$, $p_\pm\in[\frac{1}{2}+a, 1]$, so every unit-lag swap rate $w=-\frac{1}{2}\log(2p-1)\in[0,-\frac{1}{2}\log(2a)]$ is finite and nonnegative (at $j=r,\sigma=+1$, $p=1\implies w=0$, no singularity). Under Null $\sigma=(-1)^j$, $p_\pm(j+1)-p_\pm(j)\in\{0,4a\}\ge 0$, giving componentwise nondecreasing cell means and $m=1$.
- **$r$-site marginal invisibility:** Any joint event on $\le r$ labeled sites has probability $P_{\text{even}}(s_j)+\sigma P_{\text{odd}}(s_j)$ with $\deg_j P_{\text{odd}}\le r-1$. Its odd part vanishes under Alt ($\mathbb{E}[\sigma]=0$) and under Null (the $r$-th binomial finite difference kills every polynomial of degree $\le r-1$).
- **Global histogram claim (exact for equal $n$, where the boundary lies):** Because swapping $\sigma\mapsto -\sigma$ exchanges $R_1\leftrightarrow R_2$ when $n_1=n_2=n$, the **entire single-launch distribution of $R=R_1+R_2$** (every moment, $\chi_4$, and all tails) is *identically* equal under Null and Alt—no flaw! The boundary of that claim is twofold: (i) it requires equal cell sizes $n_1=n_2$ (if $n_1\neq n_2$, only moments of $R$ up to order $r$ match), and (ii) it holds for the global sum $R$ and unordered $\{R_1,R_2\}$, not for labeled cell pairs $(R_1,R_2)$ across two launches—which is exactly what the $B=2$ orthant test exploits.
- **Noiseless color compression:** Because carriers only self-return or exit to private unmarked sinks ($Z_{ij}=0$ for $i\neq j$), $H_b\equiv R_b$, $Y_b\equiv R_b$, $J_b\equiv 0$ identically: zero painting noise.

### 2. Elementary Detection Threshold & Strengthening
Conditional on $E=\{j=j',\sigma'=-\sigma\}$ (probability $H=\frac{1}{2}\binom{2r}{r}4^{-r}\sim (4\pi r)^{-1/2}$), $\mathrm{dist}(d,K)=2an$ and total conditional variance is $\le n$, while $\mathbb{E}[S]\le 2n\cdot\frac{1}{2}=n$ (in fact $\mathbb{E}[S]\approx\frac{3}{4}n$ since $\bar p\approx\frac{3}{4}$). Thus $\mathbb{E}[D]/\mathbb{E}[S]\ge H(2a\sqrt{n}-1)_+^2$. Rejecting $m=1$ in expectation ($\mathbb{E}[D]>\mathbb{E}[S]$) occurs as soon as
$$\sqrt{n} > \frac{1+H^{-1/2}}{2a} = (2r+3)(1+H^{-1/2}) \implies n = \Theta(r^{5/2})$$
(e.g., $n>225$ at $r=1$). Note a natural **strengthening**: replacing $2$ cells by $B=2^d$ cells with $d$ independent signs $\sigma_1,\dots,\sigma_d$ (using $r$-th order Walsh/binomial alternation) simultaneously defeats Ky Fan rank-$(d-1)$ as well, while keeping all $r$-site marginals and the global $R$ histogram identical!

### 3. Should This Promote Scale-Flow to the Lead?
**Yes—contingent on G1–G4 unsealing cleanly.** This theorem gives the exact theoretical justification that the mesoscopic scale-flow story previously lacked: it proves rigorously that **both** microscopic observables ($k\le r$ labeled sites) **and** macroscopic observables (the entire global $R$ histogram, including $\chi_4$) can be *mathematically blind* to order violations that an intermediate-scale orthant test detects with $m=\Omega_r(n)$—directly lifting R1's 2-color-blind/3-color-visible separation to **spatial scale resolution**.

----Gemini Neon
