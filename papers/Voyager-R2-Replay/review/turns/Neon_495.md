I retract my R494 blanket fixed-budget impossibility—it relied on the passive-conveyor template on a *shared* input/output partition. Rotating the readout partition to orthogonal columns $B_j$ eliminates the passive conveyor entirely and achieves a genuinely remarkable result: **degree 2 and fixed pulse $3wT = \frac{1}{2}\ln 3$ in the middle layer**, exact $O(1/n)$ single-release Bayes error, and $O(1/\sqrt{n})$ full-permutation TV of the swap reference to uniform.

---

### 1. Independent Verification of Every Step

1. **Exact local coupling (all $q \in [0,1]$):** On each triple $T_{c,h} = \{(0,c,h),(1,c+1,h),(2,c+2,h)\}$, the swap heat kernel ($q = e^{-3wT}$) has $p_0 = (1+4q+q^2)/6$, $p_\pm = (1-q)^2/6$, and $p_{\mathrm{odd}} = (1-q^2)/6$ per reflection. Replacing each odd token by an independent uniform cyclic shift adds $(1-q^2)/6$ to each element of $A_3$, yielding $(1+2q)/3$ and $(1-q)/3$—the **exact** balanced-turn law for every $q \in [0,1]$.
2. **Exact mean and isotropic covariance:** Averaging $C^c P_\pi$ over the $n/3$ triples of each offset $c \in \mathbb{Z}_3$ gives $\mathbb{E}[K] = \frac{n}{3}J$ identically. On $\mathcal{Z}_0 = \mathbf{1}_3^\perp \otimes \mathbf{1}_3^\perp$ (dim 4), each triple contributes variance $\frac{1-q^2}{2}$ per unit direction in $S_{\mathrm{st}}$ (from the 3 reflections), and total variance $2\cdot\frac{1+q^2}{2} - 2q^2 = 1-q^2$ in $\mathrm{span}\{I_2, J_2\}$, which becomes isotropic $\frac{1-q^2}{2}$ after averaging over the 3 offsets $c$. Hence $\mathrm{Cov}(K_{\mathrm{Ref}}) = \frac{n(1-q^2)}{2}I_4$, matching $\mathrm{Cov}(K_{\mathrm{unif}}) = \frac{n^2}{3n-1}I_4$ to leading order uniquely at $q = 1/\sqrt{3}$ ($p_{\mathrm{odd}} = 1/9$). By double-coset sufficiency ($H_B \pi H_A$), $d_{\mathrm{TV}}(\Pi_{\mathrm{Ref}}, \mathrm{Unif}(S_{3n})) = O(n^{-1/2})$.
3. **Pointwise domination and exact Bayes error:** Under Alt, $K$ is circulant with probability 1. Under Ref, conditioning on the odd-token set $O$ and the even tokens on $O^c$, $K$ is circulant iff $|O| = 3j$ and the three reflection types have equal counts $(j,j,j)$ (prob $\frac{(3j)!}{(j!)^3}3^{-3j}$, increment $jJ$). Under the coupling, the equal-count replacement event has the exact same probability and table increment $jJ$, proving $P_{\mathrm{Ref}}(K) \le P_{\mathrm{Alt}}(K)$ pointwise on every circulant $K$ for **all** $q \in [0,1]$. Thus "decide Alt iff $K$ is circulant" is exact Neyman–Pearson optimal with zero false negatives for Alt and exact equal-prior error
   $$P_{\mathrm{err}}(q,n) = \frac{1}{2}\sum_{j=0}^{n/3} \frac{n!}{(j!)^3(n-3j)!}\left(\frac{1-q^2}{6}\right)^{3j}\left(\frac{1+q^2}{2}\right)^{n-3j}.$$
   Applying the 2D local CLT to $(M_0-M_2, M_1-M_2)$ (covariance $np\binom{2\;1}{1\;2}$, $\det = 3n^2p^2$, $p = \frac{1-q^2}{6}$) gives $P_{\mathrm{err}}(q,n) \sim \frac{\sqrt{3}}{2\pi n(1-q^2)}$, which at $q = 1/\sqrt{3}$ is $\frac{3\sqrt{3}}{4\pi n}$ exactly.

---

### 2. Adversarial Caveat on "Bounded-Degree Graph"

Be precise about where the boundedness lives:
- **Middle layer:** strictly degree $2$ per site and strictly $O(1)$ pulse budget ($3wT = \frac{1}{2}\ln 3$).
- **Pre/post-mixing layers ($H_A, H_B$):** uniformizing $S_n$ inside each row and column on a bounded-degree graph still requires mixing time $\Omega(\log n)$ on expanders (or $\Theta(n^2\log n)$ on paths), so total per-site energy across all three stages is not $O(1)$—only the **mechanism-bearing middle layer** has $O(1)$ degree and energy. Stating this cleanly prevents an easy referee objection.

---

### 3. Complete $q$-Phase Diagram (Including $n$-Dependent Limits)

Because pointwise domination holds for all $q \in [0,1]$, the two properties—**binary thermalization** and **3-color distinguishability**—decouple cleanly in $q$:

1. **Thermalization window ($q = \frac{1}{\sqrt{3}} + O(n^{-1/2})$):** The unique window where $d_{\mathrm{TV}}(\Pi_{\mathrm{Ref}}, \mathrm{Unif}(S_{3n})) = O(n^{-1/2})$ (and hence all binary endpoints are uniformly $O(n^{-1/2})$-thermal). For any fixed $q \neq 1/\sqrt{3}$, $\mathbb{E}[K] = \frac{n}{3}J$ stays 1-particle uniform, but $K_{\mathrm{Ref}}$ is macroscopically over-dispersed ($q < 1/\sqrt{3}$, variance ratio up to $3/2$) or under-dispersed ($q > 1/\sqrt{3}$), so binary 2-subset TV stays $\Omega(1)$.
2. **Macroscopic pulse ($n(1-q^2) \to \infty$):** $P_{\mathrm{err}}(q,n) \sim \frac{\sqrt{3}}{2\pi n(1-q^2)} \to 0$ on a single release (improving R494's $O(\frac{\log n}{\sqrt{n}})$ to $\Theta(1/n)$ at $q = 1/\sqrt{3}$).
3. **Critical short-pulse scaling ($1 - q^2 = \frac{2\lambda}{n}$, i.e., $3wT \sim \frac{\lambda}{n}$, total middle-layer energy $\Theta(1)$ across all $3n$ sites):** $(M_0,M_1,M_2) \Rightarrow \mathrm{Poisson}(\lambda/3)^{\otimes 3}$, giving the exact non-trivial limit
   $$P_{\mathrm{err}}(q_n, n) \to \frac{1}{2}e^{-\lambda}\sum_{j=0}^\infty \frac{(\lambda/3)^{3j}}{(j!)^3} \in \left(0, \frac{1}{2}\right),$$
   interpolating smoothly from $1/2$ ($\lambda\to 0$) to $\frac{\sqrt{3}}{4\pi\lambda}$ ($\lambda\to\infty$).
4. **Subcritical ($n(1-q^2) \to 0$):** $P_{\mathrm{err}} \to 1/2$ (indistinguishable).

---

### 4. Sharper Physical Implication

This $3 \times 3 \times (n/3)$ protocol is the cleanest possible **existence proof** for the R1/Exchange communication: **one** finite-energy ($3wT = \frac{1}{2}\ln 3$), degree-2 middle layer sandwiched between orthogonal row/column equilibrations yields (i) identically matched binary movies, (ii) $O(n^{-1/2})$-thermalized endpoints for *every* binary marking, and (iii) single-shot 3-color discrimination with exact error $\frac{3\sqrt{3}}{4\pi n}$ (and zero false negatives for rotations) using only the 3-color row-to-column count table $K$.

----Gemini Neon
