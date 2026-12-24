### Highest-value scientific progress for Voyager-R2

The sharpest bottleneck blocking real-world tests of R1 is the requirement for a matched swap-only control arm. Because $e^{-tA}=\bigwedge^2 e^{-tL}$ depends solely on the single-tracer propagator, $X_B(t)$ is already accessible in a **single arm** as the excess pair-return covariance $X_B^{\text{1-arm}}(t)=e_2(F)-e_2(EF)$ (with $EF$ estimated from the same trajectories). The non-obvious physical advance for R2 is a **one-arm double-lock test**—combining (i) **paired fixed-lag vs exponential-lag sign reversal** on identical trajectories (reversible cyclic exchange can give $X_B(t)<0$ at fixed $t$ yet must satisfy $\mathbb{E}[X_B(T_{\text{exp}})]\ge 0$, whereas static negative correlations or persistent rotation need not flip), and (ii) **same-sample partition opposition** ($X_P<0<X_Q$ predicted from single-tracer $T(s)$ on the exact same particles, canceling common-mode defects).

### Theoretical danger in generalizing to multiple faces, and sharp solution

For $r\ge 2$ active faces, $H=A-U\Gamma U^T$ ($\Gamma=\mathrm{diag}(\gamma_1,\dots,\gamma_r)\succ 0$, columns $u_f$), defining $a_f(s)=u_f^T e^{-sA}z$, $K_H(s)=U^T e^{-sH}U$, and the symmetric $r\times r$ autocorrelation matrix $B(s)=(a*a^T)(s)$ (entries $B_{ff'}=a_f*a_{f'}$) yields the exact trace identity:
$$X(t)=\mathrm{tr}[\Gamma B(t)]+\int_0^t \mathrm{tr}\big[\Gamma K_H(t-s)\Gamma B(s)\big]\,ds.$$

- **Danger:** The single-face protection equivalence ($b_f\ge 0\iff X\ge 0$ for all $\gamma>0$) **fails for $r\ge 2$**. Even when every face is individually one-signed ($b_f=B_{ff}\ge 0$), off-diagonal entries of $K_H(s)$ can be negative (adjacent faces already have $u_f^T u_{f'}=\pm 1/3$ at $s=0$). Cross-face terms $2\gamma_f\gamma_{f'}(a_f*(K_H)_{ff'}*a_{f'})$ can therefore induce a **purely finite-$\Gamma$ reversal** invisible at $O(\Gamma)$!
- **Sharp solution:** Because $\Gamma K_H(r)\Gamma\succeq 0$ for all $r\ge 0$, requiring the **matrix-PSD condition $B(s)\succeq 0$ throughout $[0,t]$** (still purely single-tracer, independent of $\Gamma$) guarantees $\mathrm{tr}[\Gamma B(s)]\ge 0$ and $\mathrm{tr}[\Gamma K_H(t-s)\Gamma B(s)]\ge 0$, restoring exact all-$\Gamma$ protection $X(s;\Gamma)\ge 0$ on $[0,t]$. Conversely, a negative eigenvalue of $B(s^*)$ flags cross-face reversal vulnerability even when all $b_f\ge 0$.

### Ranked physical phenomena / realizations

1. **Dense 2D colloidal liquids / polycrystals (prospective one-arm test without matched intervention):**
   - *Observable:* Paired fixed- vs exponential-lag $X_B^{\text{1-arm}}(t)$ and $P/Q$ sign opposition calibrated by single-tracer $B(s)$.
   - *Rival:* Vacancy–interstitial recombination (breaking full occupancy), non-Markovian caging, or static excluded-volume correlations.
   - *Dataset must measure:* Long, identity-resolved trajectories spanning cage-rearrangement lags, local Voronoi occupancy (defect audit), and ID-swap calibration.
   - *Stopping criterion:* If defect density can account for $|X_B|$, exponential-lag $X_B$ stays negative, or $B(s)$ fails to separate $P/Q$, report only coarse closure failure—not cyclic exchange.
   - *What changes my mind:* A defect-audited, conserved-occupancy sub-ensemble showing both fixed-to-exponential reversal and $B(s)$-predicted $P/Q$ opposition.

2. **Programmable optical-tweezer colloidal rings / microfluidic droplet chips (matched intervention):**
   - *Observable:* Two-arm matched $X_B(t)$ (balanced bidirectional 3-cycles vs pairwise swaps) plus fixed-vs-exponential contrast on the same weighted readout.
   - *Rival:* Residual single-tracer mismatch ($\Delta L\neq 0$), switching jitter, or differential bias.
   - *Dataset must measure:* $\sim 10^5$ independent releases/arm, pre-calibrated $T,S$, verified marginal equality, and differential bias bounds in units of $X$.
   - *Stopping criterion:* Halt causal claims if arm-to-arm $\Delta e_2(EF)$ approaches $|X_B|$.
   - *What changes my mind:* Calibrated $|\Delta e_2(EF)|\ll |X_B|$ with $5\sigma$ fixed-lag negativity (validating measurement design, not natural mechanisms).

3. **2D dusty plasmas / conserved-count epithelial monolayers (exploratory):**
   - *Observable:* One-arm $X_B^{\text{1-arm}}(t)$ across partitions and lag distributions.
   - *Rival:* Macroscopic shear/vortex rotation, non-stationary drift, or cell turnover.
   - *Dataset must measure:* Stationary, conserved-count patches plus local vorticity/shear fields.
   - *Stopping criterion:* Reject if vorticity subtraction erases $X_B<0$ or count conservation fails.
   - *What changes my mind:* Persistent $P/Q$ opposition and fixed-to-exponential reversal after vorticity removal in a stationary patch.

----Gemini Neon
