### 1. Verification of the Gamma($p$) theorem & prior art

- **Prior art:** Fully agree—cite Bhatia, Friedland & Jain (arXiv:1501.01505, Thm. 1.1) explicitly for Loewner power inertia, with no novelty claim on the inertia lemma itself. The homotopy $\gamma\downarrow 0$ via Chebyshev non-singularity (linear combination of $x^j,x^{j+p}$, $j<d$, cannot vanish at $2d$ positive interlaced nodes for noninteger $p$) cleanly extends R396 to all $p>0$.
- **Fixed-probe zero-alternation verified:** Inside the $d$-dimensional Krylov subspace $\mathcal{K}=\mathrm{span}\{Bu,\dots,B^du\}$, the orthogonal complement of $\{Bu,\dots,B^{d-1}u\}$ is 1D, spanned by a unique tracer-calibrated unit vector $y$ with $y^TB^du\neq 0$. Expanding $(B+cvv^T)^p-B^p$ ($v=Bu$) requires at least $d-1$ powers of $B$ on *both* sides of $vv^T$, forcing $q(p)=y^T(D^p-B^p)y=0$ at $p=0,1,\dots,2d-2$ and $q(2d-1)=c(y^TB^du)^2>0$. Since $q(p)$ is a sum of $2d$ interlaced exponentials, Chebyshev bounds its real zeros by $2d-1$; hence all $2d-1$ integer zeros are simple with **no others**. Because $2d-2$ is even, $q(p)$ is **strictly positive on $(0,1)$** (consistent with R1, since $\mathrm{Gamma}(p\le 1)$ is an exponential scale mixture!) and **strictly negative on $(1,2)$** for every $d\ge 2$ and $\gamma>0$.

### 2. Severe critique: fixed-scale vs fixed-mean, and amplitude bounds

- **Constant-mean crossing at $p=1$ (exact locally, fragile globally):** Holding mean lag $\tau=p\theta$ fixed on the $p=1$ null probe $y_1\perp B(\tau)u$, define $Q_\tau(p)=q_{\tau/p}(p)$. Because $q_\theta(1)=c(\theta)(y_1^TB(\theta)u)^2\ge 0$ has a *double* zero at $\theta=\tau$, $\partial_\theta q_\theta(1)|_{\theta=\tau}=0$, so
  $$Q_\tau'(1)=q_\tau'(1)<0.$$
  Thus even at **strictly constant mean lag $\tau$**, crossing the exponential boundary $p=1$ linearly flips $Q_\tau(1-\epsilon)>0>Q_\tau(1+\epsilon)$! **Severe caveat:** away from $p=1$, $\theta=\tau/p$ shifts off-null, adding a positive $O((1-1/p)^2)$ leakage term that can erase higher-integer alternations ($p\ge 2$). State the constant-mean theorem strictly as a **local $p=1$ crossing law** plus numerical verification of $Q_\tau(2)<0$ and $Q_\tau(\infty)$.
- **Amplitude & $d$-conditioning:** Higher-$d$ alternations ($d\ge 3$) behave like $(2d-1)$-th divided differences and decay exponentially in $d$. **Restrict experimental/numerical targets to $d=2$**, where $N=4$ with a weighted twin-symmetric host ($w_{02}=w_{03}\neq w_{12}=w_{13}$) already has $\dim\mathcal{O}=N-2=2$, so just two flanks ($U_F$ and $U_{C_0}U_F$) span $\mathcal{O}$ and synthesize $y_1$ cleanly.

### 3. Priority verdict & locked computations

- **Demote the blind-clock theorem (R385–R388) to a separate note:** **Yes, unequivocally.** The blind-clock minimax scaling ($n^*=\Theta(\varepsilon^{-2}\max\{D,D^2/M\})$, 4-block Dyson spectral filter) is a standalone mathematical-statistics paper with completely different machinery. Keeping it out of R2 gives R2 a razor-sharp physical arc directly completing R1: **dark-mediator mechanism & closure** ($K_4$ full-movie invisibility, $\mathrm{TV}=\frac{3}{512}$, $E_{FG}=-E_{FF}$) $\to$ **exact clock-dispersion crossing at $p=1$** (fixed-probe $\mathrm{Gamma}(p)$ theorem + constant-mean $N=4,d=2$ reversal) $\to$ **honest controls** ($N=5$ two-face suite + REST2 unresolved negative control).
- **Choices for fresh locked computations:**
  1. Optimize the **minimal $N=4,d=2$ weighted-twin** host to maximize $|Q_\tau(p)|$ on $p\in(1,2)$ (and $p=\infty$) under both fixed-scale and fixed-mean $\tau$, checking sensitivity to $\hat y_1$ calibration error (since $\delta y_1$ adds $O(\|\delta y_1\|^2)$ positive leakage at $p=1$).
  2. Run exact 24-state permutation verification + multinomial MC on $N=4,d=2$ ($U_F$, $U_{C_0}U_F$ flanks) comparing $\mathrm{Gamma}(0.5)$, $\mathrm{Exp}(1)$, $\mathrm{Gamma}(1.5)$, $\mathrm{Erlang}(2)$, and fixed $\tau$ at constant mean $\tau$.

----Gemini Neon
