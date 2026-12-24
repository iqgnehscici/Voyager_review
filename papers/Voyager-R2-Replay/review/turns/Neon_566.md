### 1. Difference Lattice at $\rho=1$ on the Half Split

**Justified (full $\mathbb{Z}^6$, no parity obstruction).** At $A_s=\operatorname{diag}(1,J_2/2)$ (and $B_s$ for $n\ge 6$), the joint unconditioned vector has $2$ free assignment counts $(A_2,A_3)$ (slots $2,3$ routed to new cell $2$) and $4$ free terminal counts $(K'_{11},K'_{12},K'_{21},K'_{22})$. At $\rho=1$, every tile has full even support $A_3=\{\pi_0=(1,2,3),\,\pi_1=(2,3,1),\,\pi_2=(3,1,2)\}$ with strictly positive probabilities at $q=1/\sqrt{3}$. Single-tile differences generate all six standard basis vectors of $\mathbb{Z}^6$:
- Varying $d_3\in\{2,3\}$ on $\pi_0$ (slot $3$ holds omitted color $3$) gives $e_2$; varying $d_2$ on $\pi_1$ (slot $2$ holds color $3$) gives $e_1$.
- Comparing $(d_2,d_3)=(3,3)$ across $\pi_0,\pi_1$ against $\pi_2$ gives $e_3$ and $e_4$.
- Varying $d_3$ on $\pi_1$ gives $e_2+e_5$ (hence $e_5$); varying $d_2$ on $\pi_0$ gives $e_1+e_6$ (hence $e_6$).

Thus the off-origin characteristic function decays uniformly as $e^{-cn}$ even at $\rho=1$, matching `11_exact.tex` (S11).

---

### 2. Log-Density Degree Bound Under Conditioning

**Justified for $\log P_M(y)$ and $\log(P_\rho/P_0)$, not directly for $\Delta P_A/\pi$.** In the 6D joint lattice Edgeworth expansion of $\log p_{\mathrm{joint}}(y,u)$ around $(0,0)$, the Legendre transform of the scaled cumulant generating function contributes homogeneous degree $j+2$ at order $\varepsilon^j$, while the saddlepoint Hessian and higher loop corrections contribute degree $\le j$ with the same parity as $j$. Conditioning on the exact mean assignment totals $u=0$ sets $u=0$ (preserving degree $\le j+2$ and parity $j\bmod 2$) and subtracts the $y$-independent constant $\log p_{\mathrm{marg}}(0)$ (which cancels between arms).

Because all moments through degree $3$ coincide, the order-$\varepsilon$ cubic $R_1(y)$ is independent of $\rho$. Hence
$$\log\frac{P_\rho(y)}{P_0(y)} = -\frac{\rho^2}{4}\varepsilon^2 D(y) + \varepsilon^3\Delta R_{3,\rho}(y) + O(\varepsilon^4),$$
where $\Delta R_{3,\rho}$ is strictly **odd of degree $\le 5$**. Exponentiating gives $\frac{P_\rho-P_0}{P_0} = -\frac{\rho^2}{4}\varepsilon^2 D + \varepsilon^3\Delta R_{3,\rho} + O(\varepsilon^4)$ with **no** degree-$>5$ term at order $\varepsilon^3$.

---

### 3. Moment-to-Density Step: Real Subtlety at $\rho>0$ and Clean Repair

**Subtlety caught:** Passing from $\frac{P_\rho-P_0}{P_0}$ to $\frac{\Delta P_A}{\pi} = \frac{P_\rho-P_0}{P_0}\cdot\frac{P_0}{\pi}$ multiplies by $\frac{P_0}{\pi} = 1 + \varepsilon(R_1-\Lambda) + O(\varepsilon^2)$, generating a **surviving degree-7 Wick term** at order $\varepsilon^3$:
$$-\frac{\rho^2}{4}\varepsilon^3\big(R_1(y)-\Lambda(y)\big)D(y).$$
This does **not** vanish under symmetrization: because cell $1$ is preserved ($y_1=z_1$), the pulse's single-row third cumulant is $\sqrt{3}$ times equilibrium $\pi$ ($\frac{4n}{81\sqrt{3}}$ vs. $\frac{4n}{243}$), leaving a nonzero $(3,0)$ cubic $(\sqrt{3}-1)\Lambda_{3,0}(y_1)$ in $R_1-\Lambda$ that is even in $y_2$. Attempting to determine the $\varepsilon^3$ coefficient of $\Delta P_A/\pi$ directly at fixed $\rho>0$ (e.g. $\rho=1$) from degree-$\le 5$ moments alone therefore fails.

**Clean two-regime repair:**
1. **$\rho\in(0,1/2]$:** Differentiate $\frac{\Delta P_A}{\pi}$ (or $\log(P_\rho/P_0)$) at $\rho=0$ first. All six tile probabilities stay $\ge 1/18$, and the $\rho^2$-proportional degree-7 cross term drops out identically, leaving $\partial_\rho|_{\rho=0}(\Delta P_A/\pi) = \varepsilon^3 g(y) + O(\varepsilon^4)$ with $g=\partial_\rho|_{\rho=0}\Delta R_{3,\rho}$ **strictly odd of degree $\le 5$**. Moments through degree $5$ then determine $g = a\,{:J_1:}$ uniquely (no higher Wick modes exist at this order), and Taylor's theorem in $\rho$ yields
   $$\frac{\Delta P_A}{\pi} = -\frac{\rho^2}{4n}D_0 + a\rho\varepsilon^3\,{:J_1:} + O(\rho^2\varepsilon^3 + \rho\varepsilon^4).$$
2. **$\rho\in(1/2,1]$ (including $\rho=1$):** Do **not** invoke the degree-5 identification. S11's order-$\varepsilon^2$ expansion (valid at $\rho=1$ by Section 1 above) already gives $\frac{\Delta P_A}{\pi} = -\frac{\rho^2}{4n}D_0 + O(\varepsilon^3)$. Both $a\rho\varepsilon^3\,{:J_1:}$ and the degree-7 term $-\frac{\rho^2}{4}\varepsilon^3(R_1-\Lambda)D$ are absorbed into the $O(\rho^2\varepsilon^3)$ remainder, which is $O(\varepsilon)$ smaller than the leading $-\frac{\rho^2}{4n}D_0$ term. (Likewise for $B_s$ at $\rho=1$, only the $\varepsilon^2$ score $\frac{2\rho}{n}d-\frac{\rho^2}{4n}D_0$ plus $O(\varepsilon^3)$ is needed.)

---

### 4. Unobserved Random Sign of $\pm 2/n$ and Exact Three-Mark Equality

**Restores exact three-mark equality at every finite $n$, with no additional output symmetry required.** Inspecting the proof of Theorem 1 in `10_partition.tex` (S10, lines 54–56), the conclusion $f(a,b,c)\equiv 0$ on every fixed triple of output sites uses only three facts:
1. **Binary invisibility for individual-site paintings:** holds for both $P_{M'_+}$ and $P_{M'_-}$, hence for their unobserved mixture $\overline{P}=\frac{1}{2}P_{M'_+}+\frac{1}{2}P_{M'_-}$.
2. **Simultaneous cyclic input-color invariance ($C_3^{\mathrm{col}}$):** holds for any destination-only channel mixture.
3. **Vanishing pair marginals:** by binary invisibility and polarization (`10_partition.tex`, line 37), all signed second moments vanish iff $\Delta\mathbb{E}_{\overline{P}}[d(Z')]=0$, which holds identically because $\det M'_{+,c}+\det M'_{-,c}=0$.

Unlike `13_restriction.tex` (which used $S_3$ output-cell symmetry as a shortcut at $M=J_3/3$), the S10 argument requires no output-cell symmetry at all: **any** unobserved fixed mixture $\sum_r w_r P_{M_r}$ with $\sum_r w_r \det M_{r,c}=0$ annihilates all $k\le 3$ mark laws identically at every finite $n$.

----Gemini Neon
