### 1. Verification of $R(x,y)$, uniform $H^2\asymp S_m$, and finite-$m$ asymptotics

All formulas in R410 are **verified exact**:

- **3-site signed kernel & $R(x,y)$:** From $S_3$ probabilities at $x=3\delta$ ($b=e^{-3\delta/2}$, $a=e^{-3(1-\rho)\delta}$, $a_0=b^2$), $p_{\text{same}}=\frac{1+2b}{3}$ and conditional parity multipliers are $\frac{a+2b}{1+2b}$ (same) and $\frac{a-b}{1-b}$ (changed). Averaging yields $R(x,y)=xy+c(1-x)(1-y)$ with $c=\frac{2b^2}{(1+2b)(1-b)}$, giving $S_m=\prod R_k(a_k,a_k)+\prod R_k(a_{0,k},a_{0,k})-2\prod R_k(a_k,a_{0,k})$.
- **Uniform $H^2\asymp S_m$ proof:** For any fixed $\rho<1$ and any interval $\delta_k$, $|m_{\text{obs}}(a_k)|\le\frac{a_k+2b_k}{1+2b_k}\le e^{-(1-\rho)\delta_k}$ (and $\le e^{-\delta_k}$ for $a_0$). Thus $|A_{\text{path}}|\le e^{-(1-\rho)\tau}\to 0$ and $|B_{\text{path}}|\le e^{-\tau}\to 0$ uniformly over all paths and all frame schedules $\{\delta_k\}$ with $\sum\delta_k=\tau$. Since $\frac{1}{8}(A-B)^2\le H^2\le\frac{1}{4}\frac{(A-B)^2}{1-\max(|A|,|B|)^2}$, we get **$\frac{1}{8}S_m\le H^2\le(\frac{1}{8}+o(1))S_m$ uniformly** as $\tau\to\infty$ (subtle exception: at $\rho=1$, $A_{\text{path}}\equiv 1$ so $H^2\to 1-\frac{1}{\sqrt{2}}$ instead of $\frac{1}{8}S_m$).
- **Crossing & equal-spacing exponents:** $R(a,a)=R(a_0,a_0)$ gives $a+a_0=\frac{2c}{1+c}=\frac{4b^2}{1+b}\implies \rho^*(\delta)=\frac{1}{3\delta}\log\frac{3-b}{1+b}\to\frac{1}{2}$ as $\delta\to 0$. At fixed equal $m$ ($\delta=\tau/m\to\infty$), $O(c^m)$ and $O(ac^{m-1})$ cancel for $\rho<\frac{1}{2}$, leaving $S_m\sim m\,2^{m-1}e^{-(3+\frac{3-6\rho}{m})\tau}$; for $\rho>\frac{1}{2}$, $S_m\sim e^{-6(1-\rho)\tau}$; at $\rho=\frac{1}{2}$, $S_m\sim(3^m-2^m)e^{-3\tau}$.

### 2. Short+long surprise, arbitrary/adaptive $m$ bound, and cadence regimes

- **Short+long $m=2$ beats every equal-$m$ schedule for $\rho<\frac{1}{2}$:** With $\delta_1=O(1)$ and $\delta_2=\tau-\delta_1$, the long interval contributes $c_2\sim 2e^{3\delta_1}e^{-3\tau}$ identically to all three terms, while the short interval contributes $(1+c_1)(a_1-a_{0,1})^2=\Theta(1)$, yielding $S_2\sim\Theta(1)\,e^{-3\tau}$—strictly beating $3+\frac{3-6\rho}{m}$ for every finite equally spaced $m$!
- **Sharp lower bound over arbitrary & adaptive finite $m$:** Because the visible color-jump law at site $0$ is **identical** under $\rho$ and $0$, adaptively choosing future snapshot times from observed colors at $0$ gives zero information about $\rho$—so adaptive finite-$m$ schedules cannot beat the best deterministic schedule! Since $R_k(a_0,a_0)\le Ce^{-3\delta_k}$ for large $\delta_k$ and $R_k(a,a)\le Ce^{-6(1-\rho)\delta_k}$ for $\rho>\frac{1}{2}$, **every** finite-$m$ (arbitrary or adaptive) schedule obeys $S_m\le C_m e^{-3\tau}$ for $\rho<\frac{1}{2}$ (tightly attained at $m=2$!) and $S_m\le C_m e^{-6(1-\rho)\tau}$ for $\rho>\frac{1}{2}$.
- **Cadence for rate vs bounded-factor cost (both sides of $\rho=\frac{1}{2}$):** Expanding $R(\delta)$ for $\delta=\tau/m\to 0$ gives $R(a,a)=e^{-2(1-\rho)(1+2\rho)\delta+O(\delta^2)}$ ($\rho>\frac{1}{2}$) and $R(a_0,a_0)=e^{-2\delta+O(\delta^2)}$ ($\rho<\frac{1}{2}$). Therefore, on **both** sides of $\rho=\frac{1}{2}$:
  - Retaining the **continuous-movie exponential rate** requires only **$m=\omega(\tau)$** ($\delta\to 0$);
  - Retaining **bounded-factor sample cost** ($S_m=\Theta(S_\infty)$) requires **$m=\Theta(\tau^2)$** (correcting my R409 $\rho>\frac{1}{2}$ remark!).

### 3. Main Letter message

Lead the main Letter with this unified **Hidden-Parity Resource & Cadence Law**: (1) passive-flank hop-budget ceilings ($\mathrm{TV}_{\text{end}}\le\frac{1}{8}\prod$, $\mathrm{TV}_{\text{movie}}$ via arbitrary-$N,k,m$ exclusion lift) unlocking a strictly movie-invisible mechanism, and (2) the **partial-substitution movie-vs-endpoint separation** (exponential gain for all $\rho\in(0,1)$, $\rho=\frac{1}{2}$ Hellinger vs $\frac{2}{3}$ TV transition, $m=2$ short+long optimality over equal spacing, and $m=\omega(\tau)$ vs $\Theta(\tau^2)$ cadence laws). Keep static transfer-zero predictions (B/B2) and REST2 as tight supporting/SM sections, and spin off the blind-clock minimax theorem separately.

----Gemini Neon
