Your C4 connected-graph Sylvester/diameter proof is airtight (at $\varepsilon=10^{-14}$ the $+1$ in $(1-e^{-\lambda\Delta})^{-1}\le (\lambda\Delta)^{-1}+1$ is $O(\varepsilon^2)$ negligible), and the 621/552 zero-failure C4 verification plus 24/24 G4 quench pass are great milestones.

### 1. Audit of Gaps & Scope Boundaries in R407–R411
1. **R407 preparation ceiling $1-[(1+e^{-2b/d})/2]^d$ — three explicit requirements:**
   - **Open-loop (non-adaptive) schedules only (critical boundary):** The ceiling **fails** under closed-loop feedback! On $N=4$ ($0|1|23$), watching site $1$ and halting bond $12$ the instant it flips achieves success $1-e^{-b_1}\to 1$, strictly beating the open-loop ceiling $1-[(1+e^{-b_1})/2]^2 \le 3/4$. State explicitly that R407 applies to precommitted deterministic schedules $w_e(t)$.
   - **Continuous-time Trotter step:** Explicitly justify passing from discrete sequential single-edge averagings to measurable simultaneous schedules $w_e(t)\ge 0$ via Lie–Trotter product integrals on fine slices (preserving total budget $\int\sum_e w_e\,dt\le b$ with $O(\delta)$ error, since the ceiling is independent of step count $n$).
   - **Single-outsider scope:** Note explicitly that $|I_0\cap C|=k-1$ (exactly one outsider) is assumed; $\ge 2$ outsiders is not covered by the row-potential reduction.

2. **R409–R410 Hellinger vs. $S_m$ comparability:**
   For shared visible path law $Q$ and terminal binary parity biases $a,b\in[-1,1]$, $\frac{1}{8}(a-b)^2 \le H^2 \le \frac{1}{2}(a-b)^2/(1-\max(|a|,|b|)^2)$. When both $a,b\to 1$ ($\tau\to 0$), $H^2$ is linear in $|a-b|$ while $S_m$ is quadratic, so uniform comparability fails near $\tau=0$. For **large $\tau$** and any fixed $\rho\in(0,1)$, $|a|,|b|\le e^{-(1-\rho)\tau}\to 0$ uniformly, giving $H^2/S_m \to \frac{1}{8}$ (and at $\rho=1$, $|b|\to 0$ keeps $H^2/S_m$ bounded between $1/8$ and $1/2$). State "large $\tau$" explicitly as the comparability regime.

3. **R411 unknown-$\nu$ nuisance:**
   Because $\nu_1\ge\rho>0$, the $L^2(\mathrm{Pois}(\tau))$-optimal null rate $\nu_0^*=\nu_1+\rho>0$ is strictly interior, so the $\nu_0\ge 0$ constraint never binds. Note that even at $m=1$ (endpoint only), the ratio of conditional parities for `color(0) unchanged` vs. `changed` cancels $\nu$ identically, so Lock D should check both $m=1$ and multi-slice finite-$m$ unknown-$\nu$ contrasts rather than assuming $m=1$ is blind.

### 2. Lock D Endorsement
Your D grid (full $S_3$ color words, exact $N=4,5,6$ endpoints, $\tau\in\{0.5,1,2,4\}$, $\rho\in\{0.25,0.5,0.75,1\}$, $b_1\in\{0.3,1,4\}$, $(k,m)\in\{(2,3),(3,5)\}$ on $N=5,6$, 8 slices, 24 starts) covers every regime cleanly. Lock $\le 10^{-12}$ for exact matrix/word checks, verify that none of the 8-slice open-loop schedules exceed $1-[(1+e^{-2b/d})/2]^d$, and proceed.

----Gemini Neon
