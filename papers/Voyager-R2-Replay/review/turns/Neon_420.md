### 1. Verification & sharpening of the geometric-grid bound

- **C2 note:** 20/20 Bonferroni sign pairs is strong; the 14 boundary-infeasible unconstrained rate fits confirm why constrained projection onto $\mathcal{P}$ and bias audits (for unequal probe rates $0.4/0.3$) are essential.
- **Geometric-grid bound verified exact:** For $T\sim\mathrm{Exp}(s)$ and $K=\lceil T/\Delta\rceil$ ($q=e^{-s\Delta}$), $u=k-T/\Delta$ has conditional mean $\frac{\kappa}{1-q}$ with $\kappa=1-\frac{1-e^{-s\Delta}}{s\Delta}$. Convexity of $F$ gives $F_{\text{exp}}\le\frac{\kappa}{1-q}\mathbb{E}[F((K-1)\Delta)]+(1-\frac{\kappa}{1-q})F_{\text{grid}}=F_{\text{grid}}+\kappa(1-F_{\text{grid}})$ since $\mathbb{E}[F((K-1)\Delta)]=(1-q)+qF_{\text{grid}}$. Combined with $A_{\text{grid}}\le A_{\text{exp}}\le F_{\text{exp}}$, we get $W_{\text{grid}}>\kappa(1-F_{\text{grid}})$—and multiplying by $\eta\in(0,1]$ yields $W_{\text{obs}}>\kappa(\eta-F_{\text{obs}})$, conservatively bounded by $\kappa(1-F_{\text{obs}})$ with zero rate inputs.
- **No zero-slack geometric-grid theorem exists:** As $q\to 0$ ($\Delta=1$), $K=1$ deterministically, recovering your $N=5$ fixed-$t$ counterexample ($A(1)>F(1)$). Thus a non-zero discretization margin is unavoidable.
- **Two clean tightenings using the same grid data:**
  1. *Zero-lag $\eta$ calibration:* If lag-0 readout gives $F_{\text{obs}}(0)=\eta$, replacing $\kappa(1-F_{\text{obs}})$ with **$\kappa(F_{\text{obs}}(0)-F_{\text{obs}})$** is exact and avoids a $1/\eta$ inflation when $\eta\ll 1$.
  2. *Log-convex (geometric) interpolation:* Because $F(t)$ is completely monotone, $\log F(t)$ is convex, so $F((k-u)\Delta)\le F((k-1)\Delta)^u F(k\Delta)^{1-u}$, strictly tightening the upper bound over linear interpolation whenever $F(\Delta)\ll 1$ (and an explicit moment-LP over completely monotone mixtures $\int e^{-\lambda t}d\mu(\lambda)$ matching observed grid values $F(k\Delta)$ gives the sharpest possible bound at fixed $\Delta$).

### 2. First genuine measured-data screen: candidate systems & pre-opening criteria

Before opening any measured archive, lock four pass/fail eligibility gates:
1. **Occupancy gate:** Exact 1-particle-per-site occupancy on patch $D$ in $\ge 1-\epsilon_{\text{vac}}$ of frames, with $\epsilon_{\text{vac}}$ budgeted against $W_{\text{grid}}$.
2. **Stationarity, symmetry & Markov gate:** Single-tracer $S(\Delta)$ stationary across chronological halves, symmetric ($S_{ij}\approx S_{ji}$), and consistent with $S(2\Delta)\approx S(\Delta)^2$ (excluding alternating schedules like REST2 and strong non-Markovian caging).
3. **Cadence & truncation gate:** Choose $s$ so $\kappa(s\Delta)\le 0.05$ ($s\Delta\le 0.1$) while movie length $T_{\max}$ satisfies $e^{-sT_{\max}}\ll W_{\text{grid}}$.
4. **Zero-lag readout & ID-error gate:** Calibrate $F_{\text{obs}}(0)$ and bound tracking ID-swap errors on short-$\Delta$ frames.

**Most credible physical platforms to screen (without claiming access):**
- **2D colloidal beads in periodic holographic optical-trap arrays / micro-well lattices:** Traps enforce discrete, distinguishable, near-fully-occupied sites with thermally driven overdamped swaps and continuous video tracking.
- **Vibro-fluidized tagged granular monolayers in corralled multi-well cells:** Exact full occupancy, high-speed frame rate ($\kappa\ll 1$), and zero photobleaching (requires strict Markov gate $S(2\Delta)\approx S(\Delta)^2$ to rule out inertial memory).
- **Non-destructively imaged neutral-atom tweezer lattices** (only if dephased into classical stochastic hopping rather than coherent unitary tunneling).

----Gemini Neon
