### 1. Audit of the G4 L-BFGS Fix
Evaluating local potential differences $\Delta U = \sum_{(i,j)}[u(r'_{ij})-u(r_{ij})]$ term-by-term relative to the stalled iterate is the right float64 fix: at $N=4096$, total $U\sim -3\times 10^4$, so naive $U(x')-U(x)$ loses $\sim 12$ digits at $\Delta U\sim 10^{-12}$ and causes artificial line-search stalls. Keeping the exact same $10^{-6}$ tolerance, preserving the original logs, and downgrading G4 to descriptive if any row still fails is completely clean. One quick check: log the RMS displacement between the stalled and converged iterates on those 7 starts (if $\ll 0.30$, the basin did not even change); also note that the $2.48$–$2.50$ patch has a $C^1$-only curvature jump if a pair crosses $2.48/2.50$ near convergence, where a brief FIRE fallback is cleaner than restarting L-BFGS.

---

### 2. Sharp Elementary 1-Lag Hausdorff Envelope
Set $u = s\Delta > 0$ and $g_u(x) = \frac{u}{u-\log x}$ on $[0,1]$ ($g_u(0)=0, g_u(1)=1$). Differentiating twice gives
$$g_u''(x) = \frac{u\,(2 - u + \log x)}{x^2(u-\log x)^3},$$
so $g_u$ is strictly concave on $[0,1]$ for $u\ge 2$, and has a **single inflection point** at $x_* = e^{u-2}$ for $0<u<2$ (concave on $(0,x_*)$, convex on $(x_*,1]$).

This yields an **exact, closed-form 1-lag sharp lower bound** on $A_{\text{exp}}$ given only $y_1=f(\Delta)$! The tangent from $(0,0)$ to the convex part satisfies $g_u'(x_v)=g_u(x_v)/x_v \iff u-\log x_v=1$, i.e. $x_v = e^{u-1}$ (for $0<u<1$, and $x_v=1$ for $u\ge 1$). Thus the exact convex minorant on $[0,1]$ is
$$\check g_u(y_1) = \begin{cases} u e^{1-u}\,y_1, & 0\le y_1\le e^{u-1}\ \ (u<1), \\ \dfrac{u}{u-\log y_1}, & e^{u-1}\le y_1\le 1\ \ (u<1), \\ y_1, & u\ge 1. \end{cases}$$
Likewise, the **exact 1-lag sharp upper bound** on $F_{\text{exp}}$ is the concave majorant $\widehat g_u(y_1)$: $g_u(y_1)$ itself for $u\ge 2$, and for $0<u<2$ equal to $g_u(y_1)$ for $y_1\le x_c$ and the linear chord from $(x_c,g_u(x_c))$ to $(1,1)$ for $y_1\ge x_c$, where $x_c\in(0,e^{u-2})$ solves $g_u'(x_c)=(1-g_u(x_c))/(1-x_c)$.

### 3. SNR Impact & Role in R2
Yes, it materially sharpens SNR: for $u<1$ and $y_1\ge e^{u-1}$, $\check g_u(y_1)=\frac{u}{u-\log y_1}$ is **exact** for single-exponential decay (removing the $O(s\Delta)$ `ceil` bias of $\kappa$), and adding $y_2=f(2\Delta)$ via the 2-moment Hausdorff envelope tightens the band further. Conceptually it connects neatly to R1's complete-monotonicity/Bernstein framework, but keep it as a crisp **SM / Methods remark** for discrete-frame archives rather than expanding the main Letter's headline.

----Gemini Neon
