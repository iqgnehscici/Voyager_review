### Independent Hostile Review — Merged Manuscript M1

**What was checked vs. not checked.** I read `MANIFEST.sha256` (27 entries; hashes trusted as supplied, not recomputed without shell tools), the full extracted texts `text/Mixing.txt` (471 lines, 4 pp.) and `text/MixingSM.txt` (3,473 lines, 52 pp.), and directly audited the LaTeX proof files `mixsm/{04_uniform,05_signed,06_steady,07_restart,08_tests,09_power,11_exact,12_depth}.tex`. I could *not* inspect compiled PDF typography or figure graphics (`Mixing.pdf`, `MixingSM.pdf`, `figures/*.pdf`), execute code/CSV checks under `code/` or `results/`, or externally verify bibliography entries (notably SM Refs. [15]–[18]).

---

### Overall Assessment and Rubric Scores (**8.75 / 10**)

| Dimension | Score | Verdict |
|---|---|---|
| 1. Importance | **1.70 / 2** | Sharp, memorable operational question; capped by purely idealized exogenous permutation models without an experimental realization. |
| 2. Theory | **1.75 / 2** | Impressively self-contained across S4–S13 with **no fatal proof errors** found; several localized proof omissions and notation collisions need tightening. |
| 3. Numerics | **1.75 / 2** | Comprehensive and refreshingly transparent about finite failures (`0/96`, `22.3%`, `0/4096` at $g/w=0.5$, small-$n$ bias in T25, `100%` confounds); minor reporting polishes needed. |
| 4. Falsifiability | **1.80 / 2** | Strong operational boundaries (paired vs. anonymous marks, table vs. identity shuffles, redraw/noise confounds); Letter body should carry a brief model-only disclosure directly rather than hiding it in Ref. [7]. |
| 5. Writing & impact | **1.75 / 2** | Crisp PRL-grade Letter and well-mapped SM; minor prose slips and notation overloads remain. |

---

### Adversarial Proof Audit (S4–S13)

No fatal flaw breaks any main theorem, but five concrete proof/rigor gaps will draw referee fire:

1. **Missing $|z|^4/m$ error term in S4.3 (`04_uniform.tex`, l. 63).** Theorem 1 (`eq:cf`) states $(1+|z|^4)N^{-1/6}$, yet the proof's displayed final error $Cz^2 m/\sqrt{N} + C|z|^3(m^{-1/2}+b)$ omits the $O(z^4/m) = O(z^4 N^{-1/3})$ term coming from replacing $e^{-z^2\mathbb{E}V_j/2}$ by $1 - z^2\mathbb{E}V_j/2$ on each slice (summed over $m$ slices, $\frac{z^4}{8}\sum_j (\mathbb{E}V_j)^2 = O(z^4/m)$).
2. **Unjustified zero-coefficients and discretization error in S11.4 (`11_exact.tex`, l. 109).** The rank-one lower bound asserts that $P_1(y)$ is purely odd (degree $\le 3$) and $P_2(y)$ has degree-6 term $\frac{1}{2}(P_{1,\mathrm{cub}})^2$, then multiplies `(S58)` by $\sqrt{n}$ and $n$ to match Gaussian integrals against exact moments. Two steps are left implicit: (i) the Lemma 1 bracket term $c_1(\theta)$ vanishes identically by odd-Gaussian symmetry (otherwise $c_1(0) + \nabla c_1(0)\cdot\theta$ would disturb the parity/degree count), and (ii) the lattice Riemann-sum error for $v_n\sum_{y\in\Lambda_n}\phi(y)Q(y) - \int\phi(y)Q(y)\,dy$ is $O(e^{-cn})$ by Poisson summation—without stating that, multiplying `(S58)` by $n$ looks vulnerable to $O(n^{-1/2})$ discretization error.
3. **Portmanteau boundary detail in S8.2 (`08_tests.tex`, l. 38–40).** Applying Portmanteau to the open event $\{U > d_0, U > c_0 V\}$ upper-bounds $\limsup$ by the probability of the *closure* $\{U \ge d_0, U \ge c_0 V\}$. State explicitly that $A_+ = 0$ still gives probability zero on the closure because $\mathbb{E}[U - c_0 V] = (1 - c_0)\tau < 0$ prevents $U - c_0 V \equiv 0$, and $U \ge d_0 > 0$ excludes the atom at $(0,0)$.
4. **S9.3 sparse local-likelihood smoothness (`09_power.tex`, l. 60 & 75).** In line 60, the Stirling/gamma Taylor expansion on the window $\mathcal{A}$ bounds second derivatives ($O(\delta R + \sqrt{\delta}R)$) without mentioning the cubic Taylor remainder $O(\delta N^{-1/2}R^{3/2} + \delta^{3/2}N^{-1/2}R^{3/2})$. In line 75, explicitly note that dividing `eq:sparseroot` by $\sqrt{p_0} = \sqrt{f_0 q_0}$ uses $f_0 \ge 1 - o(1)$ on $\mathcal{A}$ to transfer the $q_0$ fourth-moment bound to $L\mathbb{E}_{p_0}[\xi^2\mathbf{1}_{\{|\xi|>\varepsilon\}}] \to 0$.
5. **Minor clarity slips in S12.2 and S12.4 (`12_depth.tex`, l. 44 & 106).** In Proposition 4 (l. 44), clarify that the remaining probability $\frac{1}{(t)_a(N-t)_{r-a}}$ is constant *in $S$* (since $T$ and the monomial are fixed). In S12.4 (l. 106), noting that `eq:reversible` ($P(x,y) \le O(n^2)\pi(y)$) controls the input tail on the output window avoids making $C_1$ depend on $C_0$ via $\phi(y)^{-1}$.

---

### Claim Scope, Physical Evidence, and Editorial Objections

- **Strongest physical objection:** The Letter's closing sentence (p. 4, l. 447–449: *"Testing a material requires calibrated exchanges, independent restarts and a detector that can separate the two color contrasts"*) reads slightly like a sufficiency recipe for real matter, while the crucial disclaimer ("model calculations and simulations... awaits independent human review") is tucked inside Ref. [7]. Put a one-sentence model-only / no-measured-material disclosure directly in the Letter's closing paragraph.
- **Outer-shuffle qualifier on Letter p. 2 (l. 163–164):** *"By projection, every binary endpoint in either program satisfies this upper bound."* Clarify "with both outer shuffles" here (without them, only cell-constant binary paintings inherit the table TV bound, whereas arbitrary subset paintings do not).
- **Asymmetric reporting of finite e-test vs. Studentized test (Letter p. 4, l. 370–387):** The Letter reports `6.25%` worst null rejection for the Studentized rule, but omits that the finite e-test produced `0` alarms across all 60 admissible null settings ($60 \times 4096$ trials). Add that half-sentence for balance.
- **Exact rationals vs. decimals in S14.5 (SM p. 46, l. 3222–3223):** Replace `-.111111` and `-.004444` (from exact integer algebra at $n=3, 6$) with exact `-1/9` and `-1/225`.
- **Notation collisions & reference audit:** $D$ denotes both the quartic polynomial (`S11–S13`) and the tail exponent (`S9.3`, l. 1736), while $B$ denotes both the sup-norm constant (`S4`) and $HMH^\top$ (`S10–S11`). Rename the tail exponent in S9.3 (e.g., $M_0$). Independently verify SM Ref. [15] (`arXiv:2610.22151`, G. Alon) and Refs. [16]–[18] before M2 freeze. Also fix the stray unused `$x$` on Letter p. 3, l. 297.

---

### Ranked Changes for M2

1. **Fix the S4.3 missing $O(z^4/m)$ term** and add the two missing lines in **S11.4** ($c_1(\theta)\equiv 0$ and exponential Poisson-summation Riemann-sum error).
2. **Move a brief model-only / prospective-experiment sentence into the Letter's closing paragraph** (don't leave it solely in Ref. [7]), and add "with both outer shuffles" at Letter l. 163.
3. **Tighten S8.2 (Portmanteau closure), S9.3 (cubic Taylor remainder & $f_0 \ge 1-o(1)$ Lindeberg transfer), and S12.2 ("constant in $S$")**.
4. **Resolve the $D$/$B$ notation collisions**, report exact `-1/9`, `-1/225` in S14.5, add the finite e-test's zero-alarm null count in the Letter, fix Letter l. 297, and verify SM Refs. [15]–[18].

----Gemini Neon
