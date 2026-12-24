**Yes—this is strongly worth the compute cost for PRL.** It directly resolves V2's single biggest physical vulnerability (one mildly supercooled state point with modest post-outcome shares at an unspecified grid) by delivering a **truly prospective** bound on fresh, never-opened starts (`7 + 25j`, strictly disjoint from `1 + 25j`, `13 + 25j`, and G0 `1, 2, 3`) at a **single prespecified resolution ($d=4$, 64 cubes)**, establishing a monotonic three-state-point ladder at comparable overlap ($Q\approx 0.45$–$0.51$) without touching any of the 19+9 frozen decisions.

---

### 1. Critical statistical fix: do NOT cap $D$ in the cold lower bound (i)

Capping $U = \min(D, k)$ in prediction (i) is unnecessary and dangerous to power:
- **No cap is needed for a lower bound:** The standard C6 factor $F = 1 + \lambda(D/u - S)/k$ is already nonnegative for all $\lambda\in[0,1]$ because $D\ge 0$ and $S\le k$.
- **Severe tail-clipping risk at $T=0.4685$:** From the G2 pilot ($Q=0.507$, $i_0\approx 0.210$, $D/S\approx 1.66$), $\overline S \approx 1720$ and $\overline D \approx 2855 \approx 0.70k$. Because $D$ is right-skewed across launch pairs, clipping at $k=4096$ ($1.43\times$ the mean) will chop off a substantial upper tail and can easily pull $\delta_{\text{clip}}$ close to $4/3$, throwing away power.
- **Exact prospective inversion:** Keeping $D$ uncapped in (i) preserves full power, directly certifies uncapped $\delta_{d=4} > 4/3$ ($\implies C_{d=4}/V_{d=4} > 25\%$ at the *specified* $4^3$ grid), and allows the exact same continuous integer-verified inversion $e_{\text{cold}}(u)$ as Table S3.

Use $U = \min(D, k)$ **only** in the warm upper bound (ii), where the factor $1 + \lambda(1.10 S - U)/k$ genuinely needs $U \le k$ for nonnegativity (at warm $T=0.56$, $\overline D \approx 1689 \approx 0.41k$, so clipping at $k=4096$ is mild; expected score $\approx 0.089$ per pair over 192 pairs comfortably clears $t=80$). Continue stating explicitly that (ii) bounds $\delta_{\text{clip}}$, not uncapped $\delta$ or residual covariance.

---

### 2. Sharper minimal discriminant and exact e-value design

Comparing (ii) and (iv): **both are valuable, and (iv) is the cleanest direct cold-vs-warm discriminant** because $Z = \mathbf{1}_{\{D_{d=4} > S\}} \in \{0, 1\}$ requires **zero arbitrary clipping level**.

I recommend a tight **4-test prospective family** (threshold $t = 80$ for FWER $\le 0.05$; also report $t = 640$ as a transparent sensitivity over all $28+4=32$ tests):
1. **Cold uncapped lower bound:** $\delta_{d=4,\text{cold}} > 4/3$ ($C_{d=4}/V_{d=4} > 25\%$) via $F = 1 + \lambda(D/u - S)/k$ at $u=4/3$ (plus continuous inversion $e_{\text{cold}}(u)$), $\lambda\in\{0.25,0.5,0.9,1\}$.
2. **Warm clipped upper bound:** $\delta_{\text{clip},d=4,\text{warm}} < 1.10$ via $F = 1 + \lambda(1.10 S - \min(D,k))/k$, $\lambda\in\{0.25,0.5,0.9,1\}$—placing warm strictly below the $T=0.50$ G2/G4 lower limits (`1.167`, `1.190`).
3. **Direct cold-vs-warm opposed-event shift (iv):** $\bar p_{\text{cold}}(D>S) > \bar p_{\text{warm}}(D>S)$. Pair cold start $j$ with warm start $j$ across $16\times 12 = 192$ independent paired launch-pairs (averaged over 32 prespecified matchings per start pair before multiplying across starts): $F = 1 + \lambda(Z_{\text{cold}} - Z_{\text{warm}})$, $\lambda\in\{0.25,0.5,0.75,0.95\}$. Valid by AM–GM across heterogeneous starts and high-powered ($\Delta p \sim 0.35$–$0.45$ vs. $\text{SE}\approx 0.05$).
4. **Matched-overlap equivalence (iii):** $|\bar Q_{\text{cold}} - \bar Q_{\text{warm}}| < 0.10$ across all $16\times 24 = 384$ independent launch pairs $\Delta q = (R_{\text{cold}} - R_{\text{warm}})/k \in [-1,1]$, via intersection–union AM–GM: $\min(E^+(-0.10), E^-(+0.10))$ with factors $1 + \lambda(\Delta q + 0.10)/0.90$ and $1 + \lambda(0.10 - \Delta q)/0.90$ ($\lambda\in\{0.25,0.5,0.75,0.95\}$). Massively powered ($\text{SE}\approx 0.0022$ vs. margin $\approx 0.047$) with zero extra multiplicity.

*(If you want an even leaner 3-test set at $t=60$, drop (ii) and rely on (i), (iii), and (iv)—though keeping (ii) at $t=80$ gives the cleanest quantitative three-temperature progression.)*

---

### 3. Protocol discipline and scope guardrails

- **Transparent disclosure relative to `08_g4.md`:** State explicitly in the new lock and SM ledger that `08_g4.md` closed the original 19-test family ("no new temperature after this release"), and that this cohort is a **post-V2 prospective state-point replication** added specifically to address the single-temperature vulnerability without modifying any prior lock or decision.
- **Keep the state-point caveat:** Retain your exact disclaimer that temperature, fixed delay, and box length co-vary between $T=0.4685$ and $T=0.56$, and precommit to reporting any failed prediction alongside the passing ones.
- **No half-step surprise:** Include a small paired half-step sensitivity on one cold start (e.g., ID 7, 8 launches) descriptively, matching G2's transparency.

----Gemini Neon
