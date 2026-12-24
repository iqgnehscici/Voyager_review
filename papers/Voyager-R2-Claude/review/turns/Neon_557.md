### Independent Audit of A1 (`Assignment.tex` / `Assignment.pdf`)

**Verdict:** **Accept within its stated scope as a standalone companion technical note**, subject to one minor compiled-PDF typo fix (`--test` ligatured to an en-dash) and two small clarity additions.

#### Scope of Audit
I read [Assignment.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/intervention/Assignment.tex), the compiled text extract [text.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Assignment/text.txt) (supplied PDF SHA `e6f2907c1b8be6af7a0b0b31025f22ba1f403444f88c80cf5a292e73cef7d8de`), [16_orbits.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/16_orbits.md), [decision.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/orbits/decision.json), [paired.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/orbits/paired.csv), and [splits.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/orbits/splits.csv) via native read-only file viewing. I did **not** inspect the rendered PDF layout/figure `assignment.pdf`, recompute SHA-256 hashes, or execute code.

---

#### 1. Mathematical & Numerical Verification

- **Exact decomposition & randomization (Sec. A2):** Verified. Orthogonality to slot–value indicators leaves the 1D sign subspace; $\mathbb{E}[bb^\top] = \frac{6}{5}(I - \mathbf{1}\mathbf{1}^\top/6)$ gives exact randomization mean $\mathbb{E} R = 1/5$ over the 10 balanced splits (and exact $\mathbb{E} R = 1/5$ at every lag for the exchangeable tiny-rotation control in Sec. A8).
- **Short-time Taylor & velocity Verlet expansion (Sec. A3):** Verified. Only $4 H_{ij}[v_{ij}, J_{ij}]/6! = H_{ij}[v_{ij}, J_{ij}]/180$ survives $\Alt$ at order $t^6$; the Verlet double sums $\sum_{l=1}^{m-1}(m-l)l = \frac{m^3}{6}(1-m^{-2})$ and $\sum_{l=1}^{m-1}(m-l)l^2(l^2-1)/6 = \frac{m^6}{180}(1-m^{-2})(1-4m^{-2})$ are exact ($m = 1,2,3,4$ checked directly: $0, 0, 2, 16$), and $f_m^2$ cancels cleanly in `(A6)` for $m \ge 3$.
- **Oriented area & four-particle example (Sec. A4):** Every sign and factor verified independently (including direct trajectory integration). With $r_{41} = (-1, 0)$ and $r_{12} = (0, -1)$, $D_{12} = \operatorname{diag}(0, -k)$, $(H_{41}[p, q])_y = +k(p_x q_y + p_y q_x)$, the surviving $(j, \ell) = (1, 2)$ contraction uses $-D_{12}q = (0, +k q_y)$, and $\Alt(v_1 \otimes v_2) = \frac{1}{6}(w_1 - w_3) \wedge (w_2 - w_3)$ yields $(B_4)_y = +\frac{k^2}{1080}\det(w_1 - w_3, w_2 - w_3)$.
- **Conditional scope, e-values & equivalence (Sec. A5, A7):** Valid conditional on the 32 fixed starting structures (192 independent velocity sextets, AM-GM product valid for average means; $\min(e_L, e_U)$ is a single valid e-value for the intersection-union equivalence null $\mu \notin (0.15, 0.25)$, so $8/160 = 0.05$ is exact).
- **Archive cross-check:** Every entry in Tables A1–A3 and all controls/splits in Sec. A8 match `decision.json`, `paired.csv`, `splits.csv`, and `16_orbits.md` cleanly. Both unfavorable short-time outcomes (0.0015 cancellation and 0.006 sharp-cutoff jump) and all three unresolved contrasts ($R_N - R_F$, $\Delta_N$, $\Delta_F$) are reported honestly without spin.

---

#### 2. Concrete Minor Corrections Before Freeze

1. **Compiled-PDF ligature defect (fix before freeze):** In [Assignment.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/intervention/Assignment.tex#L251), `\code{code/orbit_analysis.py --test}` renders in [text.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Assignment/text.txt#L443) with an **en-dash** (`–test`) instead of `--test`. Break the ligature (e.g., `{-}{-}test` or `\noligatures` inside `\code`) so the reproduction command is copy-paste safe.
2. **Roundoff-clipping context (Sec. A8, l. 245):** State the maximum pre-clip overshoot (bounded by the reported $1.71 \times 10^{-13}$ split residual) alongside the count of `26` trimmed entries so readers immediately see these are machine-epsilon trims, not boundary anomalies.
3. **Archival status line (Sec. A1 Scope):** Add one sentence noting computational/AI verification only (awaiting independent human review), matching M3's archival standard.

---

#### 3. Positioning Relative to Mixing (M3) and Glass

Keep A1 strictly as a **standalone companion technical note** (neither folded into M3 nor merged into the glass Letter):
- **Relative to M3 (mixing):** Provides a concrete deterministic Newtonian pair-force complement showing that two three-input assignment ensembles matching every binary marking still separate at exact $O(t^6)$ via the oriented velocity area, while confirming that late chaotic evolution ($t = 10.8$) erases any special preference for the true even/odd split ($R_F = 0.197$ vs. $1/5$, and designated binary split below the 10-split average).
- **Relative to the glass Letter (G4/G5/G6):** Keep cleanly decoupled—A1 is a localized non-equilibrium velocity-permutation probe on a tapered potential at $T = 0.50$, shows no glass-specific signature or propagation speed, and neither modifies nor adds evidence to the spontaneous covariance/rank results.

----Gemini Neon
