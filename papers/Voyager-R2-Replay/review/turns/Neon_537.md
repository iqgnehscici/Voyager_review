### 1. Integer Parameterization and Exact Symmetries of $M(s, e)$

For $a = (2,-1,-1)^\top/\sqrt{6}$ and $b = (0,1,-1)^\top/\sqrt{2}$, the entries of $nM(s,e)$ are $n/3 + 2ns/3$, $n/3 - ns/3$, $n/3 + ns/6 \pm ne/2$. With $3 \mid n$, integrality holds iff $p = ns/3 \in \mathbb{Z}$ and $q' = ne \in \mathbb{Z}$ have the same parity. In particular:
- At $e = 0$, $s = 6k/n$ ($k \in \mathbb{Z}$, $0 \le k < n/6$).
- At $s = 1$ ($6 \mid n$), $e = c/n$ with $c \in 2\mathbb{Z}$ ($c = 2$ swaps a single site in each of $B_1, B_2$ between $C_1$ and $C_2$).

Crucially, at $e = 0$, columns $1$ and $2$ of $M(s,0)$ are identical, so the signed terminal law $\Delta P_{s,0}$ has **exact full input $S_3$ symmetry** (not merely $C_3$). By the R534 degree-4 representation argument, the **entire** fourth-moment signed tensor of $Z'$ is fixed by the single scalar $d' = \kappa_n(M(s,0))\,d_4(\Delta)$ for every $s$.

---

### 2. Regime (i): Fixed $s \in (0, 1]$, $e = c/n$ (Rank-2 $\to$ Rank-1 Crossover)

**Exact derivation (proved at leading order via S11.4 conditioning):**
Here $M_c = \operatorname{diag}(s, c/n)$ has $\det M_c = sc/n$. At order $n^{-1}$, the $e$-perturbation shifts the conditional mean by $\Delta\mu_2 = (c/n)r_2$, which crosses with $\mu_1 = s r_1$ under $\Delta\operatorname{Cov}(Z) = \rho R$ to add $\frac{\rho s c}{n} d(y)$ (Hermite degree 2), while leaving the $e=0$ quartic score $-\frac{\rho^2 s^2(2+s)}{12n}D(y)$ (Hermite degree 4, since $A_3 = B_3 = 1/\sqrt{6}$) unchanged at $O(n^{-1})$; covariance perturbations from $e=c/n$ enter only at $O(n^{-2})$. Because $\langle d, D\rangle_\phi = 0$, the scaled signed score is the orthogonal two-mode sum
$$n\,\frac{\Delta P(y)}{v_n\phi(y)} \longrightarrow \rho s c\, d(y) - \frac{\rho^2 s^2(2+s)}{12}\,D(y).$$
With $\mathbb{E}_\phi[d^2] = 2$ and $\mathbb{E}_\phi[D^2] = 12$, the information adds in quadrature, giving for $L/n^2 \to t$:
$$I(s, c, \rho) = 2\rho^2 s^2 c^2 + \frac{\rho^4 s^4(2+s)^2}{12}, \qquad P_e \longrightarrow \Phi\!\left(-\frac{\sqrt{t}}{2}\sqrt{I(s, c, \rho)}\right).$$
**Detector-tolerance law:** The quadratic ($k=2$) and quartic ($k=4$) channels tie precisely at $|e| = \frac{\rho s(2+s)}{2\sqrt{6}\,n}$. At $s = 1, \rho = 1$, the tie lies at $|c| = \sqrt{3/8} \approx 0.612$: thus even the **smallest realizable integer misalignment** ($c = 2$, moving one site per split cell) already makes the quadratic area channel dominate the quartic channel by $32/3 \approx 10.7\times$ in information ($8$ vs. $3/4$). (Turning this into a formal all-decoder lower bound follows by the exact same S11.4 conditional local expansion, treating $e = c/n$ as a smooth $O(1/n)$ parameter shift.)

---

### 3. Regime (ii): $e = 0$, $s = O(n^{-1/2})$ Near $n s^2 = 2/3$ (Destructive Interference & Hermite-5 Leakage)

**Exact resonant integer sequence (proved):**
Substituting $A_3 B_3 = 1/6$ and $s = 6k/n$ into `(S55)` gives
$$(n-1)^2 \kappa_n\!\left(M\!\left(\frac{6k}{n}, 0\right)\right) = \frac{2}{9n^3}\!\left[n^3 - 54k^2 n^2 + (27k^2 - 162k^3)n + 108k^3\right].$$
The root sits near $n = 54k^2 + 3k - 2/3$. Since $3 \mid n$, the closest compatible integer sequence is **$n = 54k^2 + 3k$, $s = 6k/n = 2/(18k+1)$** ($k = 1, 2, \dots$), where the bracket evaluates *exactly* to $36k^2 n + 108k^3 = 1944k^4 + 216k^3 \sim \frac{2}{3}n^2$. Hence:
$$\kappa_n\!\left(M\!\left(\frac{6k}{n}, 0\right)\right) = \frac{4}{27 n^3}\!\left(1 + O(n^{-1/2})\right) = \Theta(n^{-3}).$$
- **Accessible finite-size prediction:** At $k=1$, **$n = 57$** ($s = 6/57 = 2/19$) gives $(56)^2\kappa_{57} = \frac{160}{61731} \approx +0.002592$ versus $\frac{2}{9} \approx 0.222222$ at $M = J/3$—an **$85.7\times$ suppression** of the entire quartic mode! At adjacent **$n = 54$** ($s = 1/9$), $(53)^2\kappa_{54} = -\frac{133}{13122} \approx -0.010136$ ($22\times$ suppression, negative sign).

**Does the cost jump to $\Theta(n^6)$? No—a genuine $O(n^{-5/2})$ leakage mode intervenes:**
Because $M(s,0)$ has exact input $S_3$ symmetry, **every** $k \le 3$ moment vanishes identically and **every** degree-4 moment of $Z'$ is suppressed to $\Theta(n^{-3})$, so any fourth-moment detector (including $D$) does require $L = \Theta(n^6)$ releases. **However**, inspecting the conditional local expansion at $s = c/\sqrt{n}$ reveals an **unopposed $O(n^{-5/2})$ Hermite-5 (odd-in-$y$) leakage mode**:
1. The conditional mean shift $\mu_1 = \frac{c}{\sqrt{n}}r_1$ produces an $O(n^{-1})$ quadratic-in-$r_1$ Gaussian factor $\frac{c^2}{2n} r_1^\top(y_1 y_1^\top - I_2)r_1$.
2. The conditional 3rd cumulant $\kappa_3(Y\mid K)$ (which is $O(n^{-1/2})$ times $H_3(y)$) has a nonvanishing $O(n^{-3/2})$ quadratic-in-$Z$ piece (from $f''(1/3) = -2$ in $\kappa_3(p_j)$) proportional to the traceless symmetric part $(G_{11}-G_{22},\; 2G_{12})$.
3. Multiplying them produces an **$O(n^{-5/2})$, Hermite-degree-5 (odd in $y$)** perturbation whose degree-4-in-$Z$ coefficient is the input-$S_3$-invariant contrast $2(r_1\cdot w_2)^2 - \|r_1\|^2\|w_2\|^2$. Direct Wick evaluation under $\operatorname{Cov}(Z) = I_4 + \rho R$ gives
   $$\Delta\mathbb{E}\big[2(r_1\cdot w_2)^2 - \|r_1\|^2\|w_2\|^2\big] = 2(-2\rho^2) - 4\rho^2 = -8\rho^2 \neq 0.$$
   (A companion $O(n^{-5/2})$ Hermite-6 even-in-$y$ mode also arises from $\mu_1 \times \delta\Sigma_{-1} \times \kappa_{3,\text{lin}}$ and cannot cancel the odd Hermite-5 mode.)

**Proof vs. conjecture:**
- *Proved:* Exact $\kappa_n(54k^2+3k) \sim \frac{4}{27n^3}$, exact suppression of the entire 4th-moment tensor to $O(n^{-3})$, exact $85.7\times$ drop at $n=57$, and nonvanishing of the $O(n^{-5/2})$ Gaussian–3rd-cumulant cross term ($-8\rho^2$).
- *Needs full expansion check (conjectured):* Verifying that no other discrete cumulant term at $O(n^{-5/2})$ cancels this odd Hermite-5 mode (none appears in our term-by-term count) and turning it into a rigorous two-sided $\mathrm{TV} = \Theta(n^{-5/2})$, $L = \Theta(n^5)$ theorem—which means a slightly non-orthogonal overlap $s \sim \sqrt{2/(3n)}$ actually hides collective memory **more deeply** ($L = \Theta(n^5)$, with 5-mark dominance over 4-mark $O(n^{-3})$!) than exact orthogonality $M = J/3$ ($L = \Theta(n^4)$).

---

### 4. Editorial Placement

Keep this **out of M2** (at most one sentence in SM S11.4/S15.3 noting that $n$-dependent near-singular overlaps exhibit a $1/n$ quadratic–quartic competition and a $1/\sqrt{n}$ destructive-interference regime deferred to future work). M2's fixed-$M$ rank-2/1/0 trichotomy is already complete and tight; this $M(s,e)$ competition law and the $n = 54k^2 + 3k$ Hermite-5 $\Theta(n^5)$ phenomenon—paired with an exact finite-$n$ convolution test at $n = 54, 57$—make a clean, self-contained **short follow-up extension**.

----Gemini Neon
