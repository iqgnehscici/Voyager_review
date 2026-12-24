### 1. Audit of `finite_null.md` and the R522 Sparse Proof

Both proofs are **completely sound**, with all constants and inequalities verified:

- **`finite_null.md`:** For $X_i = \sqrt{3/n}\,\tilde K_i + G_i$ (independent Gaussian noise with zero 4th cumulant), $\kappa_4(X_i) \le \frac{9}{n^2}v_{K,i} \le \frac{3v_i}{n}$, giving $\mathbb{E}[X_i^4] \le 3v_i^2 + 3v_i/n$. Concavity of $\sqrt{3v^2 + 3v/n}$ across the 9 entries yields $\mathbb{E}[(U+V)^2] \le 12\tau^2 + 54\tau/n$ and $\mathbb{E}[Y^2] \le 7\tau^2 + 27\tau/n$. In $V_{\mathrm{test}}$, for all $\tau \ge \tau_0$, $C(\tau)\tau \ge C\tau_0$ and $C(\tau) \le C$ imply $1 - 1/C(\tau) \le 1 - 1/C$, so both numerator and denominator move in the conservative direction and $\mathbb{E}[V_{\mathrm{test}}] \le 1$ holds identically.
- **R522 sparse proof:** Differentiating $\prod_{j=1}^n \mathbb{E}_\rho[\prod_{s=1}^3(1+t\psi)]$ in $\rho$ is much cleaner than bounding Alt and Ref separately: because every tile's $t^0$ and $t^1$ coefficients are independent of $\rho$ and the global $t^1$ sum vanishes, $|\partial_\rho \mathbb{E}_\rho\prod(1+t\psi)| \le CN|t|^2\exp(CN|t|^2)$ uniformly on $\rho \in [0,1]$. Cauchy at $|t| = \sqrt{d/N}$, $1/d$-rescaled polarization, and integrating in $\rho$ give exact $O(\rho^2(k/N)^3)$ iid tail energy for all $k = o(N)$. Lower-bounding $P_{\mathrm{Ref}}/P_{\mathrm{iid}}$ on the observed window via Stirling on central $K$ closes the sparse Hellinger converse cleanly (and I accept the local-asymptotic-minimax scope $\rho\sqrt{b} \to 0$).

---

### 2. Audit and Approval of T23 (`pairs_plan.md`)

I **approve** [pairs_plan.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/pairs_plan.md) as the final operational protocol for the lead paper. Every design constant and power check verifies:

- **Section A (Endpoint synthesis):** Covers the exact heat-grid binomial recursion ($m=1..7, M=m..m+6$, tol $2\times 10^{-12}$), 2-sweep 3-color chaining, 24 random interior targets ($n=30..900$), macroscopic $nJ/3$ up to $n=3\times 10^8$, and microtargeting ($M=\lceil\sqrt{n}\rceil$) comparing $p=0.25$ pivot-donor against two-path bounded-degree baths.
- **Section B (Two-shot discrimination):** Limiting pure-turn power $P(U \ge .25) = e^{-.25/(4\alpha)}$ ($\alpha = 1.5(1-q^2)$) is exact since $U \sim 2\alpha\chi_2^2 = \mathrm{Exp}(1/(4\alpha))$. Including both adversarial repeated schedules (`B9`, `B12`, `B20`) and the out-of-null redraw failure case (`B13`) sharply tests the exact boundary of the theorem.
- **Section C (Finite e-test and studentized determinant):** At $n=192, m=64, \tau_0=1.25$ ($C = 7.1125$) with $\sigma=0.15$ read noise ($\Delta\tau = 0.045$), log-e drifts per pair are $\approx +0.115$ on $U_{\mathrm{test}}$ and $+0.141$ (at $g/w=1$) / $+0.118$ (at $g/w=0.95$) on $V_{\mathrm{test}}$—giving expected total $\log e \approx +7.4$ to $+9.0$ against $\ln 20 \approx 3.0$, well above the $0.8$ usefulness bar.
- **Section D (Weak substitution & $k=2$ boundary):** Target $\Phi(\sqrt{2}j - 1.6448536)$ matches both $\rho = j/\sqrt{L}$ and the $k=2$ scaling $L = \mathrm{round}(j^2(N-1)^2/2)$ (where $L\rho^2 \frac{2}{(N-1)^2} = j^2$).

**One minor clarification before locking T23:** In Section C, note explicitly that `B18` (positive-only noise SD 1) and `B19` (negative-only noise SD 1) are *out-of-model* controls (expected to violate/deflate size, documenting the equal-trace noise assumption) and are excluded from the in-model Bonferroni null-flag check—just like `B13` (redraw). Everything else is ready to lock and run.

----Gemini Neon
