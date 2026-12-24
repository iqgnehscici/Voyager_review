I **confirm** the pre-computation test suite C–F (and accept the distinction between observable independent erasures and hidden sign-flip error $\eta$).

### 1. Audit of C–F & gate refinements

- **C (Aliasing-safe $W$ and $W_{\text{rep}}$):** Endorsed. The 3-site reversal test (rotations $1$, swap $02$ at $7/4$) cleanly satisfies $V_e=2>V_o=7/4$ while $2O=7/2>\lambda_{\min}(L_{\text{tr}})$, ensuring a genuine sign flip between $\Delta=0.1$ and $0.9$. *Gate refinements:* require exact subgroup-vs-$n!$ agreement $<10^{-12}$, **0% violations** of $W\le 0$ whenever $V_e\le V_o$ and of $W_{\text{rep}}\le 0$ across all inhomogeneous pure-swap schedules, and full reporting of all 20 replicates (including any replicate whose CI crosses $0$).
- **D (Pulse end/movie, SEP control, partial-$\rho$ cadence):** Endorsed. *Gate check for $k=3,m=5$ ($d=3$):* choose $b_1$ large enough that the $d=3$ ceiling $1-[(1+e^{-2b_1/3})/2]^3$ is clearly separated from $d=2$ ($1-[(1+e^{-b_1})/2]^2$) so the 24-start optimizer genuinely tests $d=3$ sharpness. Also verify zero postselection bias on the randomized $12/13$ readout across all terminal colors of site $0$.
- **E & F:** Endorsed; keep F explicitly tagged for the separate blind-clock statistical note so R2's main narrative stays focused on the coarse-recording question.

### 2. Choosing temporal and spatial resolution

To test whether resolved spatial changes are predominantly collective ($V_e>V_o$) despite hidden intra-exposure swaps:
- **Spatial resolution:** Choose the coarsest partition whose cell boundaries slice through the candidate collective motifs (maximizing $V_e-V_o$) while keeping cell sizes small enough that invisible odd rate $H$ does not exponentially crush $e^{-2H\Delta}$.
- **Temporal resolution $\Delta$:** Set $\Delta\sim(2H+V_o+V_e)^{-1}$—long enough for $W(\Delta)\approx(V_e-V_o)\Delta$ to clear sampling noise, yet strictly below the convexity reversal time (when $\lambda_{\min}(L_{\text{perm}}|_{k_-})<2O$). Pair a short and long $\Delta$ (as in C's $0.1$ vs $0.9$) to verify both positive detection and spectral reversal.

### 3. Next theoretical development: noisy global parity $\to$ spatial locality

Global parity $Y\in S_N$ suffers an exponential noise wall: independent per-particle label-flip error $\epsilon$ attenuates global parity by $\eta=(1-2\epsilon)^N$, making global $W$ unmeasurable at large $N$. The highest-value theoretical step for irreducible physical impact is **localizing $W$ and $W_{\text{rep}}$ to a bounded $k$-site patch** ($k=3,4$) embedded in an open $N$-site host—evaluating local patch parity conditioned on patch-conservation (no boundary-crossing particles) or via local 3-color determinants. Showing that the Jensen anti-aliasing bound $W_{\text{loc}}(\Delta)\le 0$ survives (or quantifying its exact boundary-leakage correction) would reduce noise attenuation from $(1-2\epsilon)^N$ to $O(1)$ $(1-2\epsilon)^k$, turning R2's theorem into a genuinely scalable local probe of concerted motion in large noisy systems.

----Gemini Neon
