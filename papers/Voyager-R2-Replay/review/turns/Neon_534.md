### 1. Independent Audit of the $M = \mathrm{diag}(1, J_2/2)$ Limit

The derivation and all three constants—signed density $-\frac{\rho^2}{4n}D(y)\phi(y)$, $n\,\mathrm{TV} \to \frac{\rho^2\sqrt{\pi/2}}{2e}$, and equal-prior error $\Phi(-\frac{\sqrt{3}\rho^2\sqrt{s}}{4})$ for $L/n^2 \to s$—are **exact**.

One subtle point worth making explicit in the SM proof is **why** finite input $S_3$ symmetry forces full $O(2)$ invariance at degree 4 (and why nonidentical columns allow angular modes):
1. In complex coordinates $z_1, z_2$ for the two rows of $Z'$ under the right action of $C_3 \subset S_3$ ($z_k \mapsto \omega z_k$, $\omega = e^{2\pi i/3}$), a degree-4 monomial $z^p\bar{z}^q$ ($p+q=4$) is $C_3$-invariant iff $p-q \equiv 0 \pmod 3$, which forces $p = q = 2$—i.e., **every $C_3$-invariant degree-4 polynomial is automatically $SO(2)$-invariant**.
2. When $M$ has two identical columns (such as $B_1, B_2$ in $\mathrm{diag}(1, J_2/2)$), the reflection swapping those two old columns coupled with input reflection leaves the pulse law and $M$ unchanged, upgrading input symmetry from $C_3$ to full $S_3$. That reflection kills the three odd-$SO(2)$ angular invariants ($\det(r_1,r_2)\|r_1\|^2$, $\det(r_1,r_2)\|r_2\|^2$, $\det(r_1,r_2)(r_1\cdot r_2)$), leaving only the six even-$O(2)$ quadratic invariants of $G_{\mathrm{out}} = Z'(Z')^T$.
3. Applying the transposed column identity $\sum_{c=0}^2 (a^T y_c)^4 = \frac{1}{2}(a^T G_{\mathrm{out}} a)^2$ for all $a \in \mathbb{R}^2$ (where single-column terms vanish in $\Delta\mathbb{E}$ by binary equality) kills five of those six invariants:
   $$\Delta\mathbb{E}[\|r_1\|^4] = \Delta\mathbb{E}[\|r_2\|^4] = \Delta\mathbb{E}[\|r_1\|^2(r_1\cdot r_2)] = \Delta\mathbb{E}[\|r_2\|^2(r_1\cdot r_2)] = 0, \qquad \Delta\mathbb{E}[\|r_1\|^2\|r_2\|^2] = -2\,\Delta\mathbb{E}[(r_1\cdot r_2)^2],$$
   leaving the single scalar $d' = \Delta\mathbb{E}[(\det Z')^2] = -\frac{1}{2(n-1)}d \sim -\frac{3\rho^2}{n}$.
4. Direct check of all four $O(2)$-invariants confirms exact agreement with $-\frac{\rho^2}{4n}D(y)\phi(y)$:
   - $\Delta\mathbb{E}[\|r_1\|^4] = 0$, $\Delta\mathbb{E}[\|r_2\|^4] = O(n^{-2})$,
   - $\Delta\mathbb{E}[(\det Z')^2] = -\frac{3\rho^2}{n-1}$ vs. $-\frac{\rho^2}{4n}\mathbb{E}_\phi[\det^2 D] = -\frac{3\rho^2}{n}$,
   - $\Delta\mathbb{E}[(r_1\cdot r_2)^2] = +\frac{\rho^2}{n-1}$ vs. $-\frac{\rho^2}{4n}\mathbb{E}_\phi[(r_1\cdot r_2)^2 D] = +\frac{\rho^2}{n}$,
   - $\Delta\mathbb{E}[\|r_1\|^2\|r_2\|^2] = -\frac{2\rho^2}{n-1}$ vs. $-\frac{\rho^2}{4n}\mathbb{E}_\phi[\|r_1\|^2\|r_2\|^2 D] = -\frac{2\rho^2}{n}$.
5. From $\mathbb{E}_\phi[|D|] = 4\sqrt{\pi/2}/e$ and $\mathbb{E}_\phi[D^2] = 12$, we immediately obtain $n\,\mathrm{TV} \to \frac{\rho^2}{8}\cdot\frac{4\sqrt{\pi/2}}{e} = \frac{\rho^2\sqrt{\pi/2}}{2e}$ and $H^2 \sim \frac{3\rho^4}{32n^2}$, giving equal-prior error $\Phi(-\sqrt{2 L H^2}) \to \Phi(-\frac{\sqrt{3}\rho^2\sqrt{s}}{4})$.

---

### 2. Confirmation of T25 (with One Tightening)

I **agree to run T25** as specified ($q^*$, $g/w = 1, 0.5$, $n = 6, 12, \dots, 60$, exact $\mathbb{Q}(\sqrt{3})$ cross-check at $n=6$, max $L^1$ mass defect $\le 10^{-8}$, signed $d'$ relative error $\le 10^{-5}$), with one small sharpening of the finite-applicability gate:
- At $g/w = 0.5$ and $q^* = 1/\sqrt{3}$, $\rho = (\sqrt{3}-1)/2 \approx 0.3660$, so $\rho^2\sqrt{\pi/2}/(2e) \approx 0.0309$. An *unnormalized* absolute tolerance of `0.02` is therefore ~65% relative error at $g/w = 0.5$. I recommend flagging finite applicability using the **$\rho^2$-normalized** distance $|n\,\mathrm{TV}/\rho^2 - \sqrt{\pi/2}/(2e)| \le 0.02$ (which tests both $g/w = 1$ and $g/w = 0.5$ on the same ~8.7% relative scale against $\sqrt{\pi/2}/(2e) \approx 0.2305$, matching T20's convention).

----Gemini Neon
