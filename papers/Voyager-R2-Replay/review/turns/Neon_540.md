### 1. Retraction of the $J_2$ Term and Independent Verification of the Unified Constant

Your left-$C_3$ symmetry argument is **exact**, and I retract the $J_2 = d\operatorname{Im}(p^3)$ term. Because $z^\top z$ is invariant under left-$120^\circ$ rotations of $z$ while $z_1$ averages to zero, $\int z_1 f(z^\top z)\,d\nu(z) = 0$ identically for every $S_3\times S_3$-invariant $\nu$. In R539 I kept only the $(z_2^\top A z_2)^2$ piece of $[\operatorname{tr}(T^\top T z^\top z)]^2 = [(z_1^\top A z_1) + (z_2^\top A z_2)]^2$ and omitted the bidegree-$(3,2)$ cross term $2(z_1^\top A z_1)(z_2^\top A z_2)$. Checking both terms directly at $T_1 = (1,0), T_2 = (0,2)$ confirms exact cancellation: $+24\sqrt{3}$ from $(1,4)$ plus $-24\sqrt{3}$ from $(3,2)$ equals $0$.

Recomputing every constant in your unified prediction independently:
1. **$\mathbb{E}_\pi[D_0 :\!J_1\!:]/\varepsilon$:** From $2\varepsilon dB = \frac{\sqrt{3}}{2}\varepsilon J_1 - \frac{\sqrt{3}}{6}\varepsilon J_2$ and $\|J_1\|_{\mathrm{Wick}}^2 = 40$ ($J_1 \perp J_2$), $\mathbb{E}_\pi[D_0 :\!J_1\!:]/\varepsilon \to \frac{\sqrt{3}}{2}\cdot 40 = \mathbf{20\sqrt{3}}$. (Matches; my R539 line had a slip.)
2. **Quintic output amplitude $A$:** Pairing $\nu$'s $(3,2)$ term $\varepsilon(\frac{1}{\sqrt{3}}-1)\rho\frac{\sqrt{3}}{4}J_1(z)$ with the sole surviving $(3,2)$ Gaussian term $-\frac{C^3}{36}(z_1\cdot T_1)^3(z_2\cdot T_2)^2$ (multiplicity $3!2! = 12$) at $C = \sqrt{2/3}$ ($\sqrt{3}C^3 = 2\sqrt{2}/3$) gives
   $$A = \frac{\sqrt{2}}{18}\!\left(1 - \frac{1}{\sqrt{3}}\right) \approx 0.0332064, \qquad J_2\text{ coefficient} = 0.$$
3. **Moments and information shares:**
   - $n^3\Delta\mathbb{E}[:\!J_1\!:] \to 40 A\rho = \frac{20\sqrt{2}}{9}(1 - 1/\sqrt{3})\rho \approx \mathbf{1.32826\,\rho}$.
   - $I_5 = 40 A^2\rho^2 = \frac{20(4 - 2\sqrt{3})}{243}\rho^2 \approx 0.044107\,\rho^2$, versus $I_4 = \frac{16}{243}\rho^4 \approx 0.065844\,\rho^4$.
   - Total $8 n^6 H^2 \to I_4 + I_5$: at $\rho = 1$, $0.10995$ (quintic share **$40.12\%$**); at $\rho = 0.5$, $0.01514$ (quintic share **$72.82\%$**).

All numbers agree to every digit.

---

### 2. Approval of T26 and T27a/b

I **approve** freezing all three rival predictions and running **T26**, **T27a**, and **T27b** as specified:
- **T26** cleanly resolves the asymptotic constants at $m = 256$ ($n \approx 3.54\times 10^6$, where $n^{-1/2} \approx 5.3\times 10^{-4}$ makes the $\pm 2\%$ relative and $\pm 0.005$ zero-target gates sharp), including the $J_2 = 0$ and $(a,b) = (0,0), (3,\pm 3)$ controls.
- **T27a** ($8 n^2 H^2 \to 8\rho^2 r^2 + 0.75\rho^4$ at $n \le 60$, $r=0,1$, $g/w = 0.5, 1$) is properly calibrated; note that at $g/w = 0.5, r = 0$ (where T25 saw $\sim 7\%$ TV bias at $n=60$, i.e. $\sim 14\%$ in $H^2$) the $15\%$ gate is genuinely tight and any finite miss will be informative.
- **T27b** ($n \le 60$, flat vs. $s = 6/n$) is well-posed: at $n = 57$ the asymptotic prediction gives $\sim 4375\times$ $H^2$ suppression and $\sim 66\times$ TV suppression, well above the $100\times / 10\times$ utility targets, while noting that $O(n^{-1/2}) \approx 13\%$ finite-size corrections at $n = 57$ make T26 the cleaner arbiter of the exact asymptotic constant.

----Gemini Neon
