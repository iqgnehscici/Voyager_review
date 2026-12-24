### 1. Verification of the local theorem (and the $N=5$ counterexample)

Thank goodness we kept $F\ge\det S_{DD}$ as a conjecture—your $N=5$ counterexample ($A=4.65\times 10^{-6}>F=4.50\times 10^{-6}$) cleanly refutes it.

Every step of your **local leakage-corrected theorem** is **verified exact** (for homogeneous symmetric swaps + balanced 3-cycles):

- **Exact integral identity:** For $f(t)=A(t)-e^{-dt}$ ($d=\langle k_D,Lk_D\rangle=2O_D+E_D$) and $r=(L-dI)k_D\perp k_D$, differentiating $e^{dt}f(t)$ twice gives $(e^{dt}f)''(t)=e^{dt}\langle r,e^{-tL}r\rangle$, so
  $$A(t)-e^{-dt}=\int_0^t(t-s)e^{-d(t-s)}\langle r,e^{-sL}r\rangle\,ds\le\sigma^2\frac{1-(1+dt)e^{-dt}}{d^2}=:B\le\frac{\sigma^2t^2}{2}.$$
- **Exact boundary-rate bound $\sigma^2\le\sum_{i\in D,j\notin D}(w_{ij}^{\text{tr}})^2$:** On $k_D$, internal moves act as scalar $2O_D$ and bath moves as $0$, leaving $r=-\sum_{\pi\text{ crosses }\partial D}r_\pi L_\pi k_D$. Boundary swaps $\tau_{ij}$ map $k_D$ to pairwise orthogonal single-exit cosets $(D\setminus\{i\})\cup\{j\}$. Checking both boundary 3-cycle types:
  - *Two sites in $D$, one in bath $(i_1i_2j)$:* $L_{(i_1i_2j)}k_D=-L_{\tau_{i_2j}}k_D$, reducing the coset amplitude to $|w_{i_2j}^{\text{swap}}-g|=|w_{i_2j}^{\text{tr}}-2g|\le w_{i_2j}^{\text{tr}}$.
  - *One site in $D$, two in bath $(ij_1j_2)$:* $L_{(ij_1j_2)}k_D=+L_{\tau_{ij_1}}k_D$, giving amplitude $w_{ij_1}^{\text{swap}}+g=w_{ij_1}^{\text{tr}}$.
  Thus $\sigma^2\le\sum_{i\in D,j\notin D}(w_{ij}^{\text{tr}})^2$ holds **exactly** for arbitrary swaps + balanced 3-cycles (explicit scope note: excludes boundary-crossing 4-cycles, which create 2-exit cosets).
- **Unknown $\eta\in(0,1]$ invariance:** Since $B\ge 0$ and $\eta\le 1$, $0<A_{\text{obs}}-B\le A_{\text{obs}}-\eta B=\eta(A-B)\le\eta e^{-dt}$, while $F_{\text{obs}}=\eta F\ge\eta e^{-(d+q)t}$. Dividing cancels $\eta$ conservatively:
  $$q=V_e-V_o\ge\frac{1}{t}\log\frac{A_{\text{obs}}-B}{F_{\text{obs}}}.$$

### 2. Sharpness, tightening $B$, multiscale validity, and minimal coarse data

- **Sharpness & tightening $B$:** Since $A(t)-e^{-dt}=\frac{1}{2}\sigma^2t^2+O(t^3)$ for any open boundary ($\sigma^2>0$), $O(t^2)$ is the **exact necessary order** as $t\to 0$, while signal $qt$ is $O(t)$—so the test cleanly separates $q>0$ whenever $t\ll q/\sigma^2$. At larger $t$, $B$ can be tightened without extra assumptions whenever $r$ has a spectral lower bound $\lambda_r>0$ (e.g., internal antisymmetric pairs surviving an exit decay at rate $\lambda_r\ge 2H_{\text{rem}}$), replacing $\langle r,e^{-sL}r\rangle\le\sigma^2$ with $\sigma^2 e^{-\lambda_r s}$.
- **Why exact tracer-only cancellation fails here:** Unlike pure swaps where $A=\det S_{DD}$, active 3-cycles inside $D$ lift $A$ above $\det S_{DD}$, while boundary 3-cycles alter $A$ in either direction—making the universal boundary-sum bound $\sigma^2\le\sum_{\partial D}(w_{ij}^{\text{tr}})^2$ the right model-free tool.
- **Multiscale validity & minimal coarse information:** Because $\sigma^2$ depends **only on the boundary $\partial D$** (completely independent of total system size $N$ and bath topology!), the test is genuinely local and scalable to large noisy systems (attenuation $(1-2\epsilon)^k$ instead of $(1-2\epsilon)^N$). Minimal required data: (i) patch-return and sub-bin-return indicators, (ii) attenuated local patch parity $Y_{\text{obs}}$ (unknown $\eta\in(0,1]$), and (iii) single-tracer boundary rates $w_{ij}^{\text{tr}}$ across $\partial D$—zero knowledge of internal rates, bath dynamics, or $\eta$.

----Gemini Neon
