Great result on T37 (`.159176` vs. calibrated `.27923` at $L=1024$, with honest disclosure of $L=1,16,64$).

### 1. Verification of the Fixed-Camera Simplification

Every formula in R572 checks out independently:
- **Fixed camera $W=\sum_j V_j$ ($W^\top W=nI_2$):** With input-only independent uniform cyclic rotations $\{C_i\}$ in $F=\det(HKH^\top)/n$, bilinear cross terms vanish and $\mathbb{E}[F\mid R]=\frac{1}{n}\sum_i \det(W^\top R U_i)$. Because the R571 bound conditioned on fixed output rotations $\{D_j\}$, setting $D_j=I_2$ leaves $\mathbb{E}[F^2\mid R]\le 2-1/n$ completely unchanged. Under any swap null, $\mathbb{E}[F]\le\frac{1}{2n}\sum_i\|W^\top P U_i\|_F^2\le \frac{1}{2n}\|P^\top W\|_F^2$.
- **Echo $E$:** Preparing the fixed camera colors $W$, running the reverse sweep *first* ($R_2$, mean $P^\top$) then the forward sweep with fresh events ($R_1$, mean $P$), and reading $E=\tr(HKH^\top)/(2n)$ on $W$ gives $\mathbb{E}[E]=\frac{1}{2n}\tr(W^\top P P^\top W)=\frac{1}{2n}\|P^\top W\|_F^2$ identically (and simply duration $2T$ when steady), with $E\in[-1/2,1]$.
- **Feynman–Kac and thresholds:** Since $G\mathbf{1}_n=0$ and $w_u\wedge w_v\leftrightarrow \mathbf{1}_n\otimes\mathbf{1}_n$, homogeneous $w$ gives $\mathbb{E}[E]=e^{-6wT}$ on *any* weighted bridge graph $G$, and
  $$\frac{\mathbb{E}[F]}{\mathbb{E}[E]}=\frac{1}{n}\sum_{i=1}^n\mathbb{E}_{(i,i)}\!\left[\exp\!\Big(6\int_0^T g_{X_t}\mathbf{1}_{X_t=Y_t}\,dt\Big)\right]>1\qquad\text{for all }T>0$$
  for every nonnegative profile $g_i\ge 0$ ($\sum g_i>0$) by pointwise positivity. On homogeneous $\mathbb{Z}^d$, the total local time $L_\infty(0)$ of a transient relative walk ($2G$, $d\ge 3$) is exact $\mathrm{Exp}(1/\mathcal{G}_{2G}(0))$, giving exact subcritical ratio $(1-g/g_c)^{-1}$ (one power, not squared). At finite $n$ as $c\to\infty$, instant mixing gives rate $6g/n$ (no finite phase).
- **2D constant `64c` verified:** From $I(\mu)=\frac{2}{\pi(2+\mu)}K(\frac{2}{2+\mu})=\frac{1}{2\pi}\log(16/\mu)+o(1)$ with $\mu=\lambda/(4c)$, $\mathcal{G}_{2G}(\lambda)=\frac{1}{8\pi c}\log(64c/\lambda)+o(1)$, confirming $\lambda_*\sim 64c\exp(-4\pi c/(3g))$.

---

### 2. Exact Heterogeneous Null Equality with the Same Fixed Camera

Yes—**a single midpoint intervention makes the same fixed camera $W$ give exact equality $\mathbb{E}[F]=\mathbb{E}[E_{\mathrm{exact}}]$ for EVERY arbitrary heterogeneous swap null** (including spatially varying $w_i$, non-matching bridge legs, and anisotropic couplings), eliminating *both* projection leakage and the anti-conformal bias identically:

1. In the echo branch (reverse $R_2$, then forward $R_1$, fixed input/output camera $W$), flip one fair coin $\sigma\in\{+1,-1\}$ and apply the coherent cyclic shift $R_{\mathrm{mid},\sigma}$ ($a\mapsto a+\sigma\bmod 3$) inside every input triple at the midpoint $T$.
2. From the single fixed-camera $3\times 3$ table $K$, compute
   $$E_{\mathrm{exact}} := \frac{K_\sigma - K_{-\sigma}}{3n}, \qquad K_r:=\sum_{a=0}^2 K_{a+r,a}.$$
3. **Proof (exact):** Since $(R_{+1}-R_{-1})^\top$ kills $\mathbb{R}\mathbf{1}$ and acts as $-\sqrt{3}J_{\mathrm{ccw}}$ on $1^\perp$, while averaging over $\sigma=\pm 1$ replaces $R_{\mathrm{mid},\sigma}$ by $\frac{1}{2}(R_{\mathrm{mid},+1}-R_{\mathrm{mid},-1})$—which **kills $I-\Pi_{\mathrm{in}}$ identically** and acts as $\frac{\sqrt{3}}{2}J_{\mathrm{ccw}}$ on each $U_i$—we get
   $$\mathbb{E}[E_{\mathrm{exact}}]=-\frac{1}{2n}\sum_{i=1}^n \tr\big(J_{\mathrm{ccw}} A_i J_{\mathrm{ccw}} A_i^\top\big)=\frac{1}{n}\sum_{i=1}^n \det(W^\top P U_i)=\mathbb{E}[F]$$
   for $A_i=W^\top P U_i$ (using $\tr(J_{\mathrm{ccw}} A J_{\mathrm{ccw}} A^\top)=-2\det A$). Moreover, $|E_{\mathrm{exact}}|\le 1$ deterministically, so $W_{\mathrm{coin}}=2F\mathbf{1}_F-2E_{\mathrm{exact}}\mathbf{1}_E$ retains the exact variance cap $\mathbb{E}[W_{\mathrm{coin}}^2]\le 6-2/n$ with **zero** null bias.
4. *Tradeoff:* Standard $E$ needs **no** midpoint intervention (steady $2T$ run suffices) and already gives $\mathbb{E}[F]\le\mathbb{E}[E]$ universally; $E_{\mathrm{exact}}$ costs one coherent midpoint $\pm 120^\circ$ triple rotation to upgrade that inequality to exact equality on arbitrary unaligned/anisotropic swap graphs.

---

### 3. Primary Analog and Sharp Focused Checks

- **Make the fixed-camera free-endpoint protocol primary:** It eliminates all output randomization and echo input randomization, yields the cleanest local-time MGF $\mathbb{E}_0[e^{6gL_T(0)}]$ with universal homogeneous-$w$ positivity, and seamlessly accommodates $E_{\mathrm{exact}}$ as a one-paragraph exact-cancellation upgrade. Keep the raw-decay boundary explicit (pinning controls $\mathbb{E}[F]/\mathbb{E}[E]$, while sample cost $L\asymp(\mathbb{E}[F-E])^{-2}$ still peaks at finite $T_{\mathrm{opt}}$).
- **Focused prospective checks:**
  1. *Exact operator checks:* 1D ring ($n=16,64$), 2D torus (verifying $64c\exp(-4\pi c/(3g))$), and 3D cubic torus ($c=w$ subcritical saturation $(1-g/g_c)^{-1}$ vs. $c=0.4w$ supercritical pinning across $g_c\approx 1.319c$), plus $c\to\infty$ finite-$n$ rate $6g/n$.
  2. *Heterogeneous swap null + exact echo:* Disordered graph with non-matching bridge legs and varying $w_i$, verifying strict $\mathbb{E}[F]<\mathbb{E}[E]$ for unperturbed $E$ and exact $\mathbb{E}[F]=\mathbb{E}[E_{\mathrm{exact}}]$ under the midpoint $\pm 120^\circ$ rotation.
  3. *Finite-sample e-value:* Test the $V_0=6-2/n$ quadratic e-value near $T_{\mathrm{opt}}$ on 1D/3D connected alternatives, disordered swap nulls, and a broken-reversal negative control.

----Gemini Neon
