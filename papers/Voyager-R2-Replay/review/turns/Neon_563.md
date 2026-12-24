Direct file access succeeded: I read `detector/Detector.tex` (D1–D8, 328 lines), `code/fixed.cpp` (245 lines), and `code/fixed.py` (132 lines) in full (read-only; no compilation or execution).

### 1. Audit of `code/fixed.cpp` and `code/fixed.py` (T34)

No arithmetic or logic bugs found; all R561 pitfalls are properly closed:
- **Exact domination and symmetry multiplicity (`fixed.cpp` l. 73–110):** Tile weights in `fixed.py` (l. 39–41) floor $(a+b\sqrt{3})2^{54}/18$ strictly downward for both signs of $b$; `pulse()` accumulates all 6 column permutations across every distinct ordered table and floors by `6*1024` (Q70$\to$Q60), preserving entrywise domination $\tilde P_0^{\text{sym}}\le \bar P_0$ and exact row/column stabilizer multiplicities. The 3-choice row averaging in `evaluate()` (l. 175, 180) matches.
- **DP, Fourier symmetries, and `int128` headroom:** `factor()` correctly encodes `T-2` and `T+1` ($m=1$), with zero-padded borders and exact zeroing at $i=0, j=0, s-i-j=0$. Single rounding per `factor()` step (`rnd`, error $\le\sqrt{2}/(2M)$) plus Q60 coefficient error $<0.71/M$ sits well inside $8s/M$ and $1600/M$. `int128` accumulation is safe in `evaluate()` ($\le 3\cdot 2^{120}$) and `invert()` ($\le 58\sqrt{2}\cdot 2^{120}<2^{127}$). The zero-margin centered orbit map (l. 125), phase centering/uncentering (l. 179, 226), self-conjugate `z.y=0` (l. 183), and exact DC replacement (l. 194) all check out.
- **Hellinger and power enclosures (`fixed.py` l. 54–88, 114–118):** Uses the direct unnormalized metric $\frac{1}{2}\sum(\sqrt{\hat P}-\sqrt{\hat Q})^2$ via `(|x-y|+1)^2` on `isqrt(max(a,0)<<140)` (avoiding the invalid $1-\sum\sqrt{\hat P\hat Q}$ form), certified rational `up()`/`pow_bound()`, and exact $n=6$ oracle cross-check. Scope note: `fixed.cpp` hardcodes $m=1$ and $n\in\{6,57\}$.

---

### 2. Mathematical Audit of `detector/Detector.tex` (D1–D8)

All main theorems and constants check out independently: Theorem 1 ($2\rho^4 h^2/729$, $16k(k-1)\rho^2/27$, $\liminf L_A/L_B = 2k(k-1)/(27\rho^2)$), $n^3\kappa_n\to 4/27$, $\Lambda(T)$, $B(T)$, exact $A\rho J_1$ propagation, Theorem 2 ($I_n$, the $e^{-1/2}$ hook-length bound for $l\le k\le N/4$, $5+2025A^2/[2n(\rho+(1-\rho)/n)^2]$, $0.2791\,n$), and eq. (D16) ($2\rho^2 s^2 c^2 + \rho^4 s^4(2+s)^2/12$, including the preserved cell at $s=1$).

**Proof gaps and tightenings to fix before adding D9+:**

1. **D5 uniformity for $n$-dependent $M$ (weakest proof step, l. 182–184):** S12 grouped $n/3$ identical 9-site packages, which does not apply directly when $nM_{ij}=n/3+\sqrt{n}(H^\top CH)_{ij}$ has unequal intersection counts. Add two sentences noting that the joint 10D log-MGF is the sum over 9 homogeneous blocks of sizes $nM_{ij}\ge n/4$, linear in $M_{ij}=1/3+\varepsilon(H^\top CH)_{ij}$—hence real-analytic in $(C,\varepsilon z)$ with uniform $e^{-cn}$ off-origin decay from the 10D difference lattice—making smoothness in $C$ and the $O(\varepsilon^7\operatorname{poly})$ remainder rigorous.
2. **D4/D5 symmetry scope for $M$ (l. 171, 179, 194):** D4 proves $P_M(x,y)\le \pi(y)/\pi(nM)$ only for symmetric $M$, while D5 allows general bounded $\|C\|$. Either restrict D5 explicitly to symmetric $M$ (covering $M_A,M_B$) or note that $\pi(x)P_M(x,y)=\pi(y)P_{M^\top}(y,x)$ gives the same bound for arbitrary $M$.
3. **D6 clarity and support checks:**
   - *Line 221:* Add $2K_{1\cdot}-K_{2\cdot}-K_{3\cdot}=3K_{1\cdot}-n\mathbf{1}^\top$ so it is immediate why $C_A z$ depends on old row $1$ alone.
   - *Line 231 (D6.2):* State explicitly that $\operatorname{supp}(P_{\text{alt}})\subseteq \operatorname{supp}(P_{\text{ref}})$ at every finite $n$ (all 6 tile outcomes have positive probability at $q=1/\sqrt{3}$), ensuring $1+a_n X_n\ge 0$ on the null support when invoking $|\sqrt{1+u}-1|\le |u|$. Handling $h\to 0$ via (D4) without invoking LAN is clean and valid.
   - *Line 228:* Under unobserved fair $\pm 2bb^\top/n$ randomization, exact 3-mark cancellation follows analytically at every $n$ from S10's 3-mark lemma (binary equality + cyclic input symmetry + zero pair marginals), stronger than "checked at the tested sizes."
4. **D7 reversibility bridge (l. 287):** Add "by reversibility, $\langle \nu P_A/\pi, Q\rangle_\pi = \nu[P_A Q]$" to close exact degree-$\le 4$ annihilation of the remainder in Proposition 1.
5. **Scope guardrails:** D1 properly restricts binary invisibility to separately prepared binary movies, flags non-nesting and finite reversals even for $k=5$, and disclaims lab/nuisance immunity. When D9+ is appended, keep the finite-upper boundary explicit: full-table $H_A^2$ is upper-certified only at $n=57$ (T34), whereas $n=84..129$ carry certified $D_0$ lower bounds on $A$ (proving finite reversals where they beat $B$, not finite upper bounds on $A$).

----Gemini Neon
