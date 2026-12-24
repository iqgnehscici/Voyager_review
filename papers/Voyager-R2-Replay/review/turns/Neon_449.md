### 1. Mathematical Audit of Difficult Steps
I re-derived the core calculations across the six notes and two stage reviews. All main theorems hold, with **five specific gaps/ambiguities** that a referee will press on:

1. **One-shot TV, repetitions, and cadence thresholds ([cadence.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cadence.md#L7-L32)):**
   - *Verified:* With $\tau=2\int w$, silent $23$-swaps give $\mathbb{E}[(-1)^K]=e^{-2(\nu-\rho)\int w}=e^{-(\nu-\rho)\tau}$; all three $M$ regimes ($\rho<2/3, =2/3, >2/3$), $S_\infty$, the two-interval leading coefficient $2e^{3\delta_1}(1+c_1)(x_1-x_{01})^2$, and the small-$\delta$ variance loss $c_r\delta^2$ with $c_r=[(1-r^2)^2+(r-r^2)^2]/4$ check out exactly.
   - *Ambiguity to fix:* Line 37's unknown-$\nu$ residual $\eta^2 e^{-2(\nu_1+\rho-2\rho^2)\tau}(1-e^{-4\rho^2\tau})$ is an $L^2(\mathrm{Pois}(\tau))$ projection—make explicit that its Hellinger optimality relies on the **large-$\tau$ small-bias regime** ($H^2\sim\frac{1}{8}\mathbb{E}[(a_J-b_J)^2]$) and **known $\tau$** (or plugged-in $\hat\tau$).
2. **Erasing uncalibrated flank rates ([cadence.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cadence.md#L3)):**
   - *Verified:* Randomly picking bond $12$ or $13$ with equal net swap probability $p$ and keeping half the reveals when site $0$ is neutral gives reveal probability $p/2$ across all 6 orders on $(0,2,3)$ without knowing $p$.
   - *Critical caveat:* This erases only the **common magnitude** $p$, **not** an uncalibrated **asymmetry** $p_{12}\neq p_{13}$ (which already reversed 2/9 signs in C2, [03_control.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/03_control.md#L20)). Similarly, prep conditioning on neutral at site $1$ erases $b_1$ from the *conditional* law only under zero background leakage, while total sample cost still carries the $2/(1-e^{-2b_1})$ prep-failure factor.
3. **Rank-one minimum on rectangular domains ([02_tracer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/02_tracer.md#L14)):**
   - *Verified:* For $D(x)=Q_{s_2}(x)-Q_{s_1}(x)$ ($s_2>s_1\implies k_1>k_2$), at any stationary point $x_0\ge 0$ we get $g'(x_0)=-\sqrt{m_1}(k_1-k_2)/(1-x_0k_1)<0$, so $D'(x)$ crosses strictly from $+$ to $-$ (coordinatewise quasiconcave).
   - *Proof detail to make explicit:* Since $D(0)=0$, the minimum over the full box is $0$ at the origin. Certifying $D(\Gamma)>0$ for all *nonzero* $\Gamma$ requires an explicit induction on the number of active coordinates: $D(0)=0$ and $D(u_ie_i)>0$ gives $D>0$ on $(0,u_i]$, and for $k$ active coordinates both endpoints $x_k=0$ and $x_k=u_k$ are positive by the $(k-1)$-coordinate hypothesis.
4. **Universal first-delay obstruction & scalar envelope ([frames.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/frames.md#L7-L28)):**
   - *Verified:* Using $\sum_{j\ge 2}e^{-\lambda j\Delta}\le (\lambda\Delta)^{-1}$, the $\varepsilon=10^{-14}$ bridge gives low-mode tail $\le 6534\varepsilon\approx 6.5\times 10^{-11}$ and high-mode tail $\approx 1.58\times 10^{-9}$, cleanly below $e^{-6}(1.26\times 10^{-6})\approx 3.12\times 10^{-9}$. The 1-frame tangent equation $u(e^a-1)=a(u+a)$ is exact.
   - *Refinement:* In [parity.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/parity.md#L28), note that the driven determinant identity is **Liouville's formula** (exact even for non-commuting $L(t)$).
5. **Six-site $\alpha(s)$ root (R449 check):**
   - For $P(s)=s^4+13s^3+44s^2-6s-116$: $P(1)=-64\neq 0$, $P(1.4)=+1.3536$, $P'(1.4)=204.62$, giving the unique positive root $s_*\approx 1.39336$ (by Descartes' rule of signs). The R400 $(s_1=1, s_2=4)$ opposite-sign pair still stands via $s_2\alpha(s_1)^2<s_1\alpha(s_2)^2$, without needing $\alpha(1)=0$.

---

### 2. How Finite Gains Limit the Companion & What to Demote
Finite-sample gains draw a stark boundary across the controlled-exchange work:
- **Severe practical bottlenecks:** Static 6-site tracer contrasts require $27$–$36$ **billion** releases/arm ([02_tracer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/02_tracer.md#L10)); the 5-site interactive calibration (E) needs $74.9$ **million** releases/seed and shifts strongly under 2% readout error ([03_control.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/03_control.md#L26)); open-patch C4 flags only $2$–$3/552$ turned models after discretization/truncation ([03_control.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/03_control.md#L22)); and F's 4-block estimator has p90 error $0.598$ vs. $0.099$ without tags ([03_control.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/03_control.md#L28)).
- **The one high-signal protocol:** The $K_4$ bracketed echo ([echo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/echo.md)) achieves $\mathrm{TV}_{\text{end}}\to 1/8$ and $\mathrm{TV}_{\text{movie}}\to 3/8$ (hundreds of releases).

**Priority & demotion plan for the standalone controlled-exchange companion:**
- **Keep as main theorems:** (1) Invisible-mediator echo + $d=m-k+1$ open-loop passive hop-budget ceilings ([echo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/echo.md)) with partial-$\rho$ cadence/unknown-$\nu$ scaling ([cadence.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/cadence.md)); (2) closed-system anti-aliasing $W/W_2$ ([parity.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/parity.md)) + open-patch resolvent domination & $\mathrm{ess\,inf}>0$ obstruction ([trace.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trace.md), [frames.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/frames.md)).
- **Demote to SM / brief remarks:** Static tracer-zero / B / B2 / E (existence & feasibility theory, not practical experiments due to $10^7$–$10^{10}$ cost and $13$–$30\%$ multi-face recall), the 1-frame Hausdorff envelope (2/552 power in C4), and the unresolved REST2 control.
- **Cut to its own short statistical note:** Blind-clock minimax F (separate question, poor finite-$n$ proof-estimator gain).

----Gemini Neon
