### 1. Verification of the composite-null projection & disappearance of $\rho=\frac{1}{2}$

Accepted on both R410 corrections (adaptive constant gains aren't excluded by shared visible laws alone; silent swaps directly give $|a_J|\le e^{-(1-\rho)\tau}$).

Your composite-null projection is **verified exact**: with $w_{23}=\nu w$ ($\nu\ge\rho$), $a_J=e^{-(\nu_1-\rho)\tau}r^J$ ($r=2\rho-1$) and composite pure-swap null $b_J(\theta)=\theta(-1)^J$ ($\theta=\eta e^{-\nu_0\tau}\in[0,1]$ absorbing both unknown $\nu_0\ge 0$ and any path-independent readout attenuation $\eta$). In $L^2(\mathrm{Poisson}(\tau))$, $\langle a_J,(-1)^J\rangle=e^{-(\nu_1+\rho)\tau}$ gives nearest null $\nu_0^*=\nu_1+\rho$ (always feasible) and orthogonal residual
$$\mathrm{Contrast}^2=\eta^2 e^{-2(\nu_1+\rho-2\rho^2)\tau}\big(1-e^{-4\rho^2\tau}\big).$$
The apparent $\rho=\frac{1}{2}$ transition was purely an artifact of fixing $\nu_0=\nu_1$; freeing the uncalibrated hidden swap rate $\nu_0$ absorbs $(-1)^J$ and leaves a smooth exponent $2(\nu_1+\rho-2\rho^2)\tau$ for all $\rho\in(0,1]$.

### 2. Parameter-free null tests, readout bias, minimax, and finite-$m$ cadence

- **Zero-parameter null test:** Under the *entire* composite null (arbitrary unknown $\nu_0,\eta,\tau$), defining the parity-corrected readout $Z:=(-1)^J Y$ gives **$\mathbb{E}[Z\mid J]\equiv\theta$ independent of $J$**! Under any $\rho>0$, $\mathbb{E}[Z\mid J]=\eta e^{-(\nu_1-\rho)\tau}(1-2\rho)^J$ decays geometrically in $J$. Thus **$\mathrm{Cov}(Z,f(J))=0$** for any $f$—e.g. the two-bin test $\mathbb{E}[Z\mid J=0]-\mathbb{E}[Z\mid J=1]=2\rho\,\eta e^{-(\nu_1-\rho)\tau}>0$—falsifies the entire pure-swap null with **no fitted parameters and no knowledge of $\nu_0,\eta,\tau$**.
- **Readout-bias check:** Conditioning on visible jumps $J$ at site $0$ does not bias $Y$ under the null, *provided* flank-3 readout efficiency is independent of the terminal color at site $0$ (guaranteed by symmetric readout across the 3 colors; an asymmetric readout that fires only for one color at $0$ can correlate detection probability with $J$ at finite $\tau$!).
- **Minimax (no oracle) & finite-$m$ cadence:** Estimating $\hat\theta=\bar Z$ adds only an $O(1)$ variance factor, so composite-null minimax sample cost at fixed error scales as $n^*=\Theta(\mathrm{Contrast}^{-2})$. At finite cadence $m$, projecting $m_{\text{obs}}(a)^{\otimes m}$ off $m_{\text{obs}}(a_0)^{\otimes m}$ gives
  $$\mathrm{Contrast}_m^2=R(a,a)^m-\frac{R(a,a_0)^{2m}}{R(a_0,a_0)^m},$$
  which likewise removes the spurious $\rho^*(\delta)$ crossing and leaves the smooth alternative-driven decay.

### 3. Two- vs three-color requirements & the physical discovery

- **Two vs three colors:** Two colors (binary movies) are strictly blind to $\rho$ by construction; **three colors** (two tagged particles + coarse neutrals) is the minimal alphabet that resolves visible jumps $J$ while keeping $\{2,3\}$ hidden.
- **Physical discovery (beyond an inference problem):** The **parity-flip invariance law** $\mathbb{E}[(-1)^J Y\mid J]\equiv\text{const}$ is a genuine, parameter-free physical symmetry of *all* pairwise reversible Markov swaps—holding for any hidden intra-bin rate $\nu_0$, any path-independent readout loss $\eta$, and any lag $\tau$. Observing $\mathbb{E}[(-1)^J Y\mid J]$ decay with visible jump count $J$ directly witnesses **concerted even-parity multi-body exchange** on a single arm, without a matched swap-only control and without calibrating the hidden bond!

----Gemini Neon
