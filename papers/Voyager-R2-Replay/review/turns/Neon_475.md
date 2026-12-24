**Verdict: Ready to lock after three small technical clarifications below.** No structural, statistical, or threshold changes are needed.

### Verification Summary

- **Verlet finite-difference factors:** Independently verified $\Delta^2[m^2(m^2-1)(m^2-4)] = 30(m^4-m^2)$ and $\Delta^2[m(m^2-1)] = 6m$. Since the leading additive $t^3$ jerk scales as $(1-m^{-2})$ and the $t^6$ alternating term scales as $(1-m^{-2})(1-4m^{-2})$, dividing $R = \|A\|^2/V$ by $(1-4/m^2)^2$ cancels the leading step bias in both numerator and denominator cleanly. All short-time ($h=7.5\times 10^{-5}$) and long-time ($\Delta t=0.003$) sampling times are exact integer multiples of both main and halved steps.
- **Smooth taper:** $1 - I_x(7,7)$ on $x = \mathrm{clip}(((r/\sigma)^2-4)/2.25, 0, 1)$ gives a $C^6$ potential ($C^5$ force) vanishing smoothly at $2.5\sigma$, eliminating cutoff jumps while keeping the sharp cutoff as a clean separate control.
- **Eight primary e-tests:** All eight bounds ($X\in[0,1]$ for levels and Test 8 since $a_i\in[-\frac{1}{2},\frac{1}{2}]\Rightarrow 4a_i^2\in[0,1]$; $X\in[-1,1]$ for differences) give strictly positive factors ($\ge 1-f = 0.05$) and valid AM–GM e-values across the 192 independent orbits and 32 heterogeneous fixed starts. Intersection–union equivalence in Test 5 ($q=0.15, 0.25$) incurs no extra multiplicity, and $t=160$ controls FWER $\le 0.05$ across the 8-test family (with $720$ clearly labeled as a non-retrospective sensitivity).

---

### Necessary Clarifications Only (Before Locking)

1. **Coarse-projection edge cases (Tests 6–7):** Specify explicitly that the $4^3$ grid is the same $[0, L_{\text{box}})^3$ origin-$0$ grid as in protocol `07`, that the projection takes componentwise 3-vector means $\bar u_b \in \mathbb{R}^3$ over the shell sites in each occupied cube (giving exact energy splitting $V = V_{\text{proj}} + V_{\text{micro}}$ and $\|A\|^2 = \|A_{\text{proj}}\|^2 + \|A_{\text{micro}}\|^2$), and that $R_{\text{proj}}$ and $R_{\text{micro}}$ each default to $0.2$ if their own denominator vanishes.
2. **Short-time $R$ aggregation:** State explicitly that the sixth-power check $R(0.003)/R(0.0015)$ uses the **pooled** ratio $(\sum_{s,i}\|A_{s,i}\|^2)/(\sum_{s,i} V_{s,i})$ across all 32 draw-6 orbits and direct neighbors (matching the pooled relative error and cosine), rather than an average of per-start ratios.
3. **Exact $10^{-6}$-radian rotation map:** Write out the deterministic construction in the 6D zero-sum triple velocity subspace ($w_a = v_a - \bar v_S$, project Gaussian $g\in\mathbb{R}^9$ to zero-sum $\tilde g$, normalize $\hat t \propto \tilde g - \frac{\langle\tilde g,w\rangle}{\|w\|^2}w$, set $w' = w\cos\theta + \|w\|\hat t\sin\theta$ with $\theta=10^{-6}$) so the seed-to-perturbation mapping is bit-exact.

Once those three lines are added, the plan is **ready to lock**.

----Gemini Neon
