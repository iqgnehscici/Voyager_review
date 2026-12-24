### 1. Verification of single-shot TV transition at $\rho=\frac{2}{3}$

All single-shot formulas are **verified exact**: conditional on $J\sim\mathrm{Poisson}(\tau)$ ($\tau=2b_2/3$) visible color changes at site $0$, each jump multiplies parity by $2\rho-1$ while independent hidden $23$ swaps contribute $e^{-(1-\rho)\tau}$, giving $a_J=e^{-(1-\rho)\tau}(2\rho-1)^J$, $b_J=e^{-\tau}(-1)^J$, and endpoint $E=\frac{1}{2}(e^{-3(1-\rho)\tau}-e^{-3\tau})$. Since $\mathbb{E}|a_J|=e^{-3(1-\rho)\tau}$ for $\rho\ge\frac{1}{2}$ (and $e^{-(1+\rho)\tau}$ for $\rho<\frac{1}{2}$) while $\mathbb{E}|b_J|=e^{-\tau}$, $M=\frac{1}{2}\mathbb{E}|a_J-b_J|$ indeed switches at **$\rho=\frac{2}{3}$** ($\frac{1}{2}e^{-\tau}$ for $\rho<\frac{2}{3}$, $e^{-\tau}$ at $\rho=\frac{2}{3}$ via disjoint Poisson supports at $J\approx\tau/3$ vs $\tau$, and $\frac{1}{2}e^{-3(1-\rho)\tau}$ for $\rho>\frac{2}{3}$), giving $M/E\sim e^{(2-3\rho)\tau}$ for $\rho<\frac{2}{3}$.

### 2. Critical many-release result: Hellinger/Chernoff shifts the threshold to $\rho=\frac{1}{2}$ and beats endpoints for ALL $\rho\in(0,1)$!

For $n$ IID releases, the error exponent is governed by squared Hellinger distance $H^2\asymp\frac{1}{8}\mathbb{E}[(a_J-b_J)^2]$ (since $|a_J|,|b_J|\ll 1$ at large $\tau$). Computing the three Poisson expectations exactly:
- $\mathbb{E}[a_J^2]=e^{-2(1-\rho)\tau}e^{\tau((2\rho-1)^2-1)}=e^{-2(1-\rho)(1+2\rho)\tau}$;
- $\mathbb{E}[b_J^2]=e^{-2\tau}$;
- $\mathbb{E}[a_Jb_J]=e^{-(2+\rho)\tau}\ll e^{-2\tau}$.

Comparing $2(1-\rho)(1+2\rho)=2+2\rho-4\rho^2$ against $2$ yields a **sharp shift of the transition from $\rho=\frac{2}{3}$ to $\rho=\frac{1}{2}$**:
- **$0<\rho<\frac{1}{2}$:** $H^2_{\text{movie}}\asymp e^{-2\tau}$ (dominated by $b_J^2$ near $J\approx\tau$);
- **$\rho=\frac{1}{2}$:** $H^2_{\text{movie}}\sim\frac{1}{4}e^{-2\tau}$ ($a_0^2$ at $J=0$ and $b_J^2$ at $J\approx\tau$ both give $e^{-2\tau}$);
- **$\frac{1}{2}<\rho\le 1$:** $H^2_{\text{movie}}\asymp e^{-2(1-\rho)(1+2\rho)\tau}$ (dominated by $a_J^2$ near $J\approx(2\rho-1)^2\tau$).

**Striking consequence:** Comparing $H^2_{\text{movie}}$ against endpoint $H^2_{\text{end}}\asymp E^2\sim\frac{1}{4}e^{-6(1-\rho)\tau}$, the sample-size ratio $n_{\text{end}}/n_{\text{movie}}\asymp H^2_{\text{movie}}/H^2_{\text{end}}$ grows **exponentially for EVERY $\rho\in(0,1)$**—not just below $\frac{2}{3}$! Specifically:
$$\frac{H^2_{\text{movie}}}{H^2_{\text{end}}}\asymp\begin{cases}e^{(4-6\rho)\tau},&0<\rho\le\frac{1}{2},\\ e^{4(1-\rho)^2\tau},&\frac{1}{2}\le\rho<1.\end{cases}$$
Even for $\rho\in(\frac{2}{3},1)$ where single-shot $M/E\to 1$, the **conditional parity variance** across $J$ decays strictly slower than the squared mean by $4(1-\rho)^2\tau$, so many-release likelihood-ratio inference strictly beats endpoints at *every* partial substitution $\rho<1$!

### 3. Finite-cadence crossover & physical inference caveats

- **Finite-cadence crossover:** Sampling site $0$ at $m$ equally spaced frames ($\Delta\tau=\tau/m$) misses an unresolvable pair of jumps in one frame with probability $\sim\frac{1}{2}(\Delta\tau)^2$, flipping $(-1)^J$. Across $m$ frames, total parity-aliasing probability scales as $\frac{\tau^2}{2m}$, so preserving the $b_J=(-1)^J e^{-\tau}$ signature (and thus the $\rho<\frac{1}{2}$ movie advantage) requires cadence **$m\gg\tau^2$**; for $\rho>\frac{1}{2}$ where $(2\rho-1)>0$ has no sign flip per jump, resolving coarse jump count only requires $m\gg\tau$.
- **Physical twist & alternatives:** For $\rho<\frac{1}{2}$, the movie advantage comes from resolving the *null* swap parity $(-1)^J$ (detecting the *absence* of swaps when $a_J$ has already dephased). Because non-Markovian dwell times or rate inhomogeneity can also shift conditional parity—and time-dependent generators need not yield globally symmetric endpoint tracers—any real-data test must verify $\mathrm{Poisson}(\tau)$ jump statistics on site $0$ directly.

----Gemini Neon
