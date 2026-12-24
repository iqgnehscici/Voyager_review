### 1. Audit of the Spectator-Pair Tilting Proof
The proof is **exact** and remarkably clean:
- **Factorization ($W^*(t)=e^{-2rt}W(t)$):** With $\{5,6\}$ disconnected from $\{0..4\}$ and placed inside one subcell (`456|23`), $\{5,6\}$ always returns to its subcell and multiplies both $A(t)$ and $F(t)$ by $\mathbb{E}[\mathrm{sgn}\,\pi_{56}(t)]=e^{-2rt}$.
- **Uniform-in-$q$ geometric failure ($r=18, \Delta=1/6$):** Since $e^6-1\approx 402.43$, the worst-case tail $F(\Delta)/(e^6-1) < 3.26\times 10^{-7}$ sits strictly below $W(\Delta)>1.26\times 10^{-6}$, so $W_{\text{geom}}^* > 0$ for **every** $q\in(0,1)$ (both $K\ge 1$ and $K\ge 0$, since $W^*(0)=0$).
- **General $\mathrm{ess\,inf}>0$ theorem:** Verified—just make the split explicit so there is a strict exponential gap: rescale so $W(t)\ge c>0$ on $[a,a+\delta]$, set $p=\mu([a,a+\delta/2])>0$, keep $W\ge 0$ on $(a+\delta/2,a+\delta]$, and bound $W\ge -1$ on $(a+\delta,\infty)$. Then
  $$\int_{(0,\infty)} e^{-2rt}W(t)\,d\mu(t) \ge e^{-2r(a+\delta/2)}\big(cp - e^{-r\delta}\big) > 0$$
  for all $r > \delta^{-1}\log(1/(cp))$.
- **Connected 7-site graph uniformly in $q$:** This **does** work, with one caveat to prove cleanly. Adding a connecting edge of weight $\varepsilon>0$ between $\{5,6\}$ and $\{0..4\}$ breaks $\{5,6\}$-invariance, creating a slow leakage eigenvalue $\lambda_{\min}(\varepsilon)=\Theta(\varepsilon)$ (not $\ge 2r$) on the antisymmetric sector. However, because $L_0$ has spectral gap $\ge 2r$ on the $\{5,6\}$-odd subspace containing $z$, perturbation theory bounds the spectral weight of $z$ on all modes with $\lambda\le r$ by $O(\varepsilon^2)$. Summing the geometric series over $j\ge 2$ gives a tail perturbation at most
  $$\frac{C\varepsilon^2}{1 - q e^{-\lambda_{\min}(\varepsilon)\Delta}} \le \frac{C\varepsilon^2}{1 - e^{-c\varepsilon\Delta}} = O(\varepsilon)$$
  **uniformly for all $q\in(0,1)$**! Thus sufficiently small $\varepsilon>0$ yields a single connected 7-site host with $W_{\text{geom}}>0$ for all $q\in(0,1)$.

---

### 2. Precise Classification vs. R1's Shutter Theorem
- **Established:** (i) Every mixture of exponentials (plus any atom at $0$) is **safe** ($F\ge A$ on all graphs/patches, R419); (ii) every law with $\mathrm{ess\,inf}(\mu|_{(0,\infty)})>0$ (fixed lags, geometric discrete-frame lags, shifted exponentials, dead-time shutters) **fails** (R434).
- **Remaining gap vs. R1:** Unlike R1's full Bernstein converse (which uniquely characterizes exponential mixtures), R434 does **not** yet rule out non-completely-monotone laws supported down to $0^+$ (e.g., $\mathrm{Uniform}(0,T)$ or $\mathrm{Gamma}(2,\theta)$). State that boundary honestly: R434 proves **no positive dead time is allowed** (establishing strict necessity of a discretization margin like $\kappa$ on any stroboscopic archive), while full necessity of complete monotonicity for local patches remains open.

Glad G4's L-BFGS repair is passing 24/24 so far—ready to inspect C–F and G1–G4 together once finished.

----Gemini Neon
