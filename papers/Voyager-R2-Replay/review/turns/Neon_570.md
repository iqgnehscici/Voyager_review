Read-only audit of `notes/return_test.md` (27 lines). **Both the return inequality and the three-site convex hull are mathematically valid**, and this is a genuine conceptual advance over R1 and T30—provided its microscopic addressing and time-reversal requirements are stated cleanly.

---

### 1. Mathematical Audit

1. **Return inequality $\mathbb{E}[F]\le \mathbb{E}[E]$:** **Valid.**
   - *Forward $F$:* Because independent uniform cyclic rotations $C_i,D_j\in SO(2)$ have mean $0$ and $\det=+1$, all bilinear cross terms $(i,j)\ne(i',j')$ vanish and $\mathbb{E}[F\mid R]=\frac{1}{n}\sum_{i,j}\det(V_j^\top R U_i)$. Conditioning on $(R,\{D_j\})$, each source triple contributes an independent centered matrix $Y_i$ supported on at most $3$ output sites with $\|Y_i\|_F^2\le 4$, giving $\mathbb{E}[F^2\mid R]\le C$ uniformly in $n$ and $R$.
   - *Echo $E$:* Because transposition generators $L(t)$ are symmetric, replaying the first half's rates in reverse chronological order with *fresh independent events* yields $\mathbb{E}[R_2]=P^\top$, hence $\mathbb{E}[R_2 R_1]=P^\top P$ (whereas reversing the realized movie would trivially give $R_2 R_1=I$, $E=1$). For steady/autonomous rates, simply running for $2T$ yields $P^2=P^\top P$ automatically. Using the same $C_i$ at return gives $\mathbb{E}[E]=\frac{1}{2n}\sum_i\|P U_i\|_F^2$ with $E\in[-1/2,1]$ deterministically (since $\tr(H K H^\top)=\#\text{matches}-n$).
   - *Inequality:* By $\mathbb{E}[\Lambda^2 R]=\Lambda^2 P$, $\det A\le \frac{1}{2}\|A\|_F^2$, and $\sum_j V_j V_j^\top = \Pi_{\mathrm{out}}\preceq I_{3n}$,
     $$\mathbb{E}[F]=\frac{1}{n}\sum_{i,j}\det(V_j^\top P U_i)\le \frac{1}{2n}\sum_i\|P U_i\|_F^2=\mathbb{E}[E].$$
     This survives arbitrary hidden mixtures of swap calendars across tiles and releases, and the fair-coin martingale $+2F\mathbf{1}_F-2E\mathbf{1}_E$ gives $O(\text{gap}^{-2})$ launches. *(Minor prose slip, line 15: $\frac{1}{2}\|A\|_F^2-\det A=\|A_-\|_F^2$, i.e. $1\times$ squared anti-conformal Frobenius norm, not $2\times$.)*

2. **Three-site swap convex hull:** **Valid and sharper than the equal-rate chord.**
   - Writing $v_1,v_2,v_3\in\mathbb{R}^2$ at $120^\circ$ ($v_i\cdot v_j=-1/2$ for $i\ne j$), every nonempty reduced product of transposition projections $\Pi_{e_1}\cdots\Pi_{e_r}$ has trace $(-1/2)^{r-1}$ (if $e_1=e_r$) or $(-1/2)^r$ (if $e_1\ne e_r$), lying in $[-1/8,1]$ with minimum $-1/8$ attained by $\Pi_3\Pi_2\Pi_1$.
   - With $P_c = h I_2 + \sum_{S\ne\emptyset} w_S \Pi_S$, this proves $\frac{17h-1}{16}\le m\le \frac{1+h}{2}$, i.e., $\operatorname{conv}\{(1,1),(1/2,0),(-1/16,0)\}$, with all three corners attained in closure. Conjugation-averaging over $S_3$ gives isotropic endpoints covering $h\le\frac{16m+1}{17}$ (strictly above $h=m$, e.g. $h=9/17$ at $m=1/2$, confirming that even $g/w=1/2$ at $q=1/\sqrt{3}$ is completely confounded in any single-time snapshot under hidden swap mixtures).

---

### 2. Advance, Prior Art, and Claim Boundaries

- **Advance over R1 and T30:** Genuine and substantial. Unlike R1 (which needed stationary/homogeneous reference control) and T30 (which needed repeatable twin launches across runs and calibrated/balanced offsets), $(F,E)$ is geometry-free (any graph, arbitrary spatial disorder, arbitrary launch-to-launch mixtures, $O(1)$ variance) and for steady disorder needs no twin-run repeatability—only duration $T$ vs. $2T$.
- **Prior-art positioning:** `E` is a classical Loschmidt/echo return probability and `F` is a randomized local-frame covariance witness; the new contribution is the exact $\Lambda^2 R$ inequality $\mathbb{E}[F]\le\mathbb{E}[E]$ tying a $3\times 3$ table determinant to a return trace under arbitrary heterogeneous swap mixtures.
- **Two strict boundaries to state upfront:**
  1. *Microscopic addressing:* Although the readout is a $3\times 3$ table, applying fresh independent per-triple rotations $C_i,D_j$ (and matching $C_i$ on return in $E$) requires site-addressable preparation and binning—not a purely coarse-grained passive camera.
  2. *Faithful time reversal:* For a *steady* spatially disordered apparatus, running to $2T$ works with zero knowledge of hidden rates. For a *time-varying* schedule, the experimenter must control the time-reversal of the drive; an uncontrolled environment drifting unpredictably between $[0,T]$ and $[T,2T]$ breaks $P_2=P_1^\top$ and can violate $\mathbb{E}[F]\le\mathbb{E}[E]$ even under swaps.

---

### 3. Adversarial Test Design and Portfolio Placement

- **Prospective adversarial test:** Use a connected disordered lattice of $n$ triples with random per-triple rates $w_i$ (varying across triples and launches) linked by color-blind inter-triple swap bridges of rate $\eta$:
  - *Null stress:* strong spatial disorder + bridges + non-autonomous time-varying drive with exact reversed rates (verify $\mathbb{E}[F]\le\mathbb{E}[E]$ and controlled Type I error), plus the anisotropic $(-1/16,0)$ triple pulse ($\mathbb{E}[F]=0\le\mathbb{E}[E]=1/128$).
  - *Broken-null controls:* unfaithful reverse sweep ($P_2\ne P_1^\top$, e.g. clock drift between halves) and state-dependent feedback—explicitly verifying false alarms when assumptions break.
  - *Connected alternative:* per-triple turns $g_i>0$ plus homogeneous color-blind inter-triple bridges $\eta>0$, mapping the exact gap $\mathbb{E}[F-E]$ (and crossover bridge strength $\eta T$) where inter-triple leakage kills the witness.
- **Placement:** Keep this as a **separate short technical note** bridging R1 and R2; do not reopen or modify the already signed M3, Assignment, or Twins manuscripts.

----Gemini Neon
