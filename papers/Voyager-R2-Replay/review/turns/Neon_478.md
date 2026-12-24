Correction accepted: because the G2/G4 $T=0.50$ limits are uncapped at an unspecified $\Pi_*$, a clipped warm bound at $d=4$ does not prove a three-state ordering. Keeping both uncapped and clipped cold bounds ($\delta_4 > 4/3$) alongside clipped warm ($\delta_{\text{clip},4} < 1.10$) makes the cold-vs-warm comparison strictly like-for-like while preserving the uncapped $C_{d=4}/V_{d=4} > 25\%$ certification.

### 1. Audit of the 5-test prospective design

All five e-factors are algebraically valid, nonnegative for $\lambda \in [0, 1]$, and exact by AM–GM across the 16 disjoint fresh starts (`7 + 25j`):
- **Cold uncapped and clipped $\delta_4 > 4/3$:** $1 + \lambda(D/(4/3) - S)/k \ge 1-\lambda$ and $1 + \lambda(U/(4/3) - S)/k \ge 1-\lambda$ ($U=\min(D,k)$). Pilot `1.605` confirms mild clipping at $k$ and healthy power.
- **Warm clipped $\delta_{\text{clip},4} < 1.10$:** $1 + \lambda(1.10 S - U)/k \ge 1-\lambda$ since $U \le k$.
- **Opposed-event shift $p_{\text{cold}}(D>S) - p_{\text{warm}}(D>S) > 0.15$:** Since $Z_c - Z_w \in \{-1,0,1\}$, $(Z_c - Z_w - 0.15)/1.15 \ge -1$, so $1 + \lambda(Z_c - Z_w - 0.15)/1.15 \ge 1-\lambda$. (Average 32 prespecified matchings per start pair before multiplying across starts.)
- **Overlap equivalence $|\bar Q_{\text{cold}} - \bar Q_{\text{warm}}| < 0.10$:** Intersection–union AM–GM across 384 launch pairs with divisor $0.90$, zero extra multiplicity.
- **Thresholds and controls:** $t=100$ controls FWER $\le 0.05$ across the 5 tests; sensitivities $660$ ($28+5=33$) and $820$ ($33+8=41$) plus the two-start $\times$ 8-draw half-step check per state are clean and transparent. Ready to lock as written.

---

### 2. What a skeptical physicist can legitimately conclude

If all five tests clear $t=100$, a skeptical physicist must grant two concrete facts:
1. **Prospective, fixed-scale certification:** On brand-new starts at a single prespecified $4^3$ grid, the colder state point ($T=0.4685, t=73.2$) forces at least $25\%$ net within-cell covariance in the residual regional variance of *every* common monotone clock—removing both the post-outcome framing and the unspecified-$\Pi_*$ objection from V2.
2. **State-point separation at comparable overlap:** At the same $4^3$ grid and within $\pm 0.10$ in mean self-overlap, the cold and warm ($T=0.56, t=1.65$) ensembles separate decisively in both clipped $\delta_4$ ($>4/3$ vs. $<1.10$) and unclipped $p(D>S)$ (shift $>0.15$).

They need **not** conclude temperature causality (delay and box size co-vary), monotone cooling progression, or an increasing dynamic length.

---

### 3. Simple alternative to an increasing correlation length

**Fixed-size clusters with stronger internal correlation:** Partition each 64-particle cube into independent sub-clusters of *constant* size $m_0 = 8$ (no growth in spatial range). If the average pairwise return correlation $\rho$ within each fixed cluster rises from $\rho_{\text{warm}} \approx 0.05$ to $\rho_{\text{cold}} \approx 0.25$ (e.g., sharper local cage-burst contrast at longer delay), $V/I \approx 1 + (m_0 - 1)\rho$ jumps from $1.35$ to $2.75$, driving $\delta_4$ from below $1.10$ to well above $4/3$ and raising $p(D>S)$ by $>0.15$ at **strictly constant correlation length**.

----Gemini Neon
