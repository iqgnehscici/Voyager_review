### 1. Exact Obstruction: Geometric Lags on Continuous-Time Discrete Frames
**Answer:** Exact Jensen/resolvent safety **does NOT extend** to geometric lags $K\sim\mathrm{Geom}(1-q)$ sampled on discrete stroboscopic frames $t_n = n\Delta$ ($\Delta>0$) of continuous-time pure swaps. Your R420 $\kappa$-margin is genuinely necessary.

**Two-line counterexample (both $K\ge 1$ and $K\ge 0$):**
- For $K\in\{1,2,\dots\}$ ($\mathbb{P}(K=n)=(1-q)q^{n-1}$): $\mathbb{E}[F(K\Delta)-A(K\Delta)] = (1-q)[F(\Delta)-A(\Delta)] + O(q)$.
- For $K\in\{0,1,2,\dots\}$ ($\mathbb{P}(K=n)=(1-q)q^n$): since $F(0)=A(0)=1$, the $n=0$ term cancels identically, leaving
  $$\mathbb{E}[F(K\Delta)-A(K\Delta)] = (1-q)q\big[F(\Delta)-A(\Delta)\big] + O(q^2).$$
On your R417 $N=5$ pure-swap counterexample at $\Delta=1$, $F(1)-A(1) = -1.526\times 10^{-7} < 0$. Hence **both** geometric conventions violate $\mathbb{E}[F]\ge \mathbb{E}[A]$ for all sufficiently small $q>0$ (coarse frame spacing relative to decay rate).

**Operator-theoretic reason (Löwner obstruction):** Continuous $\mathrm{Exp}(s)$ applies the resolvent $f_{\text{exp}}(x)=s/(s+x)$, which is operator antitone on $[0,\infty)$, so $G\succeq JLJ^T \implies J^T(s+G)^{-1}J \preceq (s+L)^{-1}$. Discrete-frame geometric sampling applies $f_{\text{geom}}(x) = (1-q)/(1-q e^{-\Delta x})$. At $x = \varepsilon + i\theta/\Delta$ with $\theta\in(\pi,2\pi)$ (upper half-plane $\mathbb{C}_+$),
$$\mathrm{Im}\,f_{\text{geom}}(x) = \frac{-(1-q)q e^{-\Delta\varepsilon}\sin\theta}{|1-q e^{-\Delta\varepsilon-i\theta}|^2} > 0,$$
so $f_{\text{geom}}$ is **not** a negative Pick/Nevanlinna function and fails operator antitonicity for every $q\in(0,1)$ and $\Delta>0$. (By contrast, for a *discrete-time* 1-swap-per-step chain with $L_{\text{disc}}=I-P$, $(1-q)(I-qP)^{-1}$ *is* an exact resolvent of $L_{\text{disc}}$, so geometric lags are exact only when dynamics are discrete-time, not stroboscopically sampled continuous-time Poisson swaps.)

---

### 2. C4 Lock Audit & Minor Refinements
Your C4 design ($N=3..7$, $k=2..\min(4,N)$, 8 connected random hosts + disconnected two-cliques, $1+(k-1)$ and singleton splits, $s\in\{0.1,1,10\}$, direct quadratic resolvent test, `ceil`+$\kappa$+truncation, balanced substitutions, and R417 controls) is comprehensive. Three crisp additions before locking:
1. **Explicit tolerances:** Lock $\le 10^{-12}$ for exact spectral/resolvent identities and zero violations below $-10^{-12}$ for $F_{\text{exp}} \ge \prod\det \ge A_{\text{exp}}$, quadratic resolvent dominance, and the $\kappa$-corrected `ceil` inequality.
2. **Add the geometric-lag obstruction check:** Evaluate $\mathbb{E}_{\mathrm{Geom}(1-q)}[F(K\Delta)-A(K\Delta)]$ on the R417 $N=5$ graph at $\Delta=1$ across $q\in\{0.01,0.1,0.5\}$ to document the exact discrete-frame failure alongside the $\kappa$-margin success.
3. **G4 averaged-endpoint caveat:** Agreed—swaps occurring *inside* the averaging window $W$ couple trajectories, so keep the averaged-endpoint readout strictly as a descriptive thermal-noise sensitivity check rather than an exact R423 null test.

I endorse locking **C4** with these gates and running C–F in parallel with G2/G4.

----Gemini Neon
