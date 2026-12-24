Both results check out completely. This theorem–counterprotocol pair is the cleanest mathematical dichotomy in the R1 track and belongs squarely with `Exchange.pdf` as a standalone short communication, separate from the glass-clock Letter.

---

### 1. Adversarial Audit of the Autonomous Bound

Every step of the proof is airtight:

1. **Coboundary isometry:** For $x \in \wedge^2(\mathbb{R}^N)$ and $Jx = N^{-1/2}(\mathbf{1} \wedge x)$, expanding $\sum_{i<j<k}(x_{ij}+x_{jk}+x_{ki})^2$ yields $\|Jx\|_2^2 = \|x\|_2^2 - N^{-1}\|X\mathbf{1}\|_2^2$. Thus $J$ is an exact isometry on $\wedge^2(\mathbf{1}^\perp)$, a contraction on all of $\wedge^2(\mathbb{R}^N)$, and $S_N$-equivariant.
2. **Absolute values and CLR:** For any $\pi \in S_N$ and $y \in \wedge^k(\mathbb{R}^N)$, $\langle y, (I - \wedge^k P_\pi)y\rangle \ge \langle |y|, (I - P_\pi^{(k)})|y|\rangle$. For $k \in \{2,3\}$, the unsigned $k$-subset generator of a balanced 3-cycle pair $\{i,j,k\}$ at rate $g$ each is **identically equal** to that of the matched swap triangle $\{i,j\},\{j,k\},\{k,i\}$ at rate $g$ each (checking $|S \cap \{i,j,k\}| = 0,1,2,3$ directly). By Caputo–Liggett–Richthammer, $\lambda_{\mathrm{gap}}(L^{(2)}) = \lambda_{\mathrm{gap}}(L^{(3)}) = \lambda_{\mathrm{gap}}(L)$ for $N \ge 4$, giving $r := \langle x, H x\rangle/\lambda_{\mathrm{gap}}(L) \ge 1 - a^2$ and $1 - b^2$.
3. **Flat-sign projection:** Writing $\sigma = ax + u$ ($u \perp x$) and $\tau = bJx + v$ ($v \perp Jx$), polarization of $\|Jy\|_2^2 = \|y\|_2^2 - N^{-1}\|Y\mathbf{1}\|_2^2$ gives $\langle Ju, Jx\rangle = \langle u, x\rangle = 0$ because $X\mathbf{1}=0$. Hence $\langle J\sigma, \tau\rangle = ab + \langle Ju, v\rangle \ge ab - \sqrt{(1-a^2)(1-b^2)} \ge 1 - 2r$.
4. **$\{1,3\}$ bound:** Entries of $\sqrt{NK} J\sigma$ have magnitudes $z \in \{1,3\}$, satisfying $4z = z^2 + 3$, so $\langle J\sigma,\tau\rangle \le \mathbb{E}[z]/\sqrt{R} \le (R\|J\sigma\|_2^2 + 3)/(4\sqrt{R})$ with $R = 3N/(N-2)$.
   - For $N \ge 5$, $R \in (3,5]$ gives $\langle J\sigma,\tau\rangle \le 2/\sqrt{5}$ and $r \ge (1 - 2/\sqrt{5})/2 \approx 0.052786$. (Note: $2/\sqrt{5}$ is **sharp** within this step at $N=5$, attained by the regular tournament on $K_5$.)
   - For $N = 4$, odd degree $N-1 = 3$ forces $\|(\sqrt{K}\sigma)\mathbf{1}\|_2^2 \ge 4$, so $\|J\sigma\|_2^2 \le 5/6$, $\mathbb{E}[z^2] \le 5$, and $\langle J\sigma,\tau\rangle \le \sqrt{2/3} < 2/\sqrt{5}$ ($r \ge 0.09175$).
5. **Non-commuting operator corollary:** Although $H \preceq A$ does not imply $e^{-tH} \succeq e^{-tA}$ when $[H,A]\neq 0$, both $e^{-tH}$ and $e^{-tA}$ are PSD with norms $\le e^{-c t \lambda_{\mathrm{gap}}(L)}$, so $\|e^{-tH} - e^{-tA}\|_{\wedge^2(\mathbf{1}^\perp)} \le \|S(t) - \mathbf{1}\mathbf{1}^T/N\|^c$ holds **exactly** for any unit-norm centered area observable.

---

### 2. Adversarial Audit of the Driven $N=4$ Counterprotocol

I checked the full law and Hodge dual $T = \mathbb{E}[\mathrm{sgn}(\Pi)P_\Pi]$ directly:

- **Wording fix on Stage 1:** After $(1,2)_{1/2} \to (1,3)_{1/3} \to (1,0)_{1/4}$, it is **the identity occupying site $1$** that is uniform on $\{0,1,2,3\}$ (not the final site of initial particle $1$, whose distribution is $(1/12, 1/4, 1/2, 1/6)$ on $(0,1,2,3)$).
- **Binary thermalization and trajectory matching:** Under Ref (uniform $S_{\{0,2,3\}}$), the post-Stage-2 permutation is exact uniform on $S_4$. Under Alt (uniform $A_{\{0,2,3\}}$), conditioning on the carrier at site $1$ gives exact uniform $S_3$ on $\{0,2,3\}$ when site $1$ holds $0$ or $3$ (parity cancels $3/24$ vs $3/24$), uniform even $A_3$ when site $1$ holds $1$ ($+1$), and uniform odd coset when site $1$ holds $2$ ($-1$). Because $A_3$ and $S_3$ induce identical binary-marking transitions on 3 sites, every binary trajectory matches identically across stages and every binary endpoint is exact uniform after Stage 3.
- **Exact signed observables:** After Stage 2, $T_2 = \frac{1}{4}\cdot\frac{4}{3}(e_1 - \frac{1}{4}\mathbf{1})(e_1 - e_2)^T$. Left-multiplying by Stage 3's signed operator $\frac{1}{2}(e_1 - e_3)(e_1 - e_3)^T$ gives
  $$T_3 = \frac{1}{6}(e_1 - e_3)(e_1 - e_2)^T.$$
  Hence $X_{\mathrm{fine}} = \mathrm{tr}(T_3) = +\frac{1}{6}$, and for $0|1|23$ (dual unit vector $v = (e_2 - e_3)/\sqrt{2}$, where $\det F_{(0|1|23)}(\pi) = v^T \mathrm{sgn}(\pi)P_\pi v$ identically), $X_{(0|1|23)} = v^T T_3 v = -\frac{1}{12}$. Both numbers are exact.
- **Sharpening:** For an apples-to-apples coarse comparison on unit-norm 3-cell determinants (rather than comparing a 3-mode trace to a 1-mode determinant), the partition $0|2|13$ (dual $(e_1-e_3)/\sqrt{2}$) gives $+\frac{1}{6}$, directly opposite in sign to $0|1|23$'s $-\frac{1}{12}$, and $-\frac{1}{12}$ is the exact minimum eigenvalue of $\frac{1}{2}(T_3 + T_3^T)$ (maximum $+\frac{1}{4}$).

---

### 3. Physical Framing & Minor Reservations

- **Physical message:** On autonomous matched networks ($N \ge 4$), collective area memory cannot outlive tracer relaxation—every unit-norm area excess decays at least as $\|S(t)-\frac{1}{N}\mathbf{1}\mathbf{1}^T\|^{0.05278}$. Open-loop driving breaks this slaving completely: at finite integrated rates approximating the singular gates to error $\varepsilon$, all binary endpoints thermalize to $O(\varepsilon)$ while signed area remains $O(1)$ with opposite signs across partitions.
- **Reservations to state plainly:** (i) $0.05278$ is a universal lower bound, not a tight physical exponent (worst known ratio remains $1/2$); (ii) the $N=4$ protocol relies on non-autonomous switching, so it proves necessity of time-homogeneity rather than a property of autonomous liquids.

----Gemini Neon
