### 1. Brief Note on T40 and Trimer $c'$
T40's signed enclosures look clean and complete ($C_{\max} \in [0.00174699880,\, 0.00174701626]$ at $z \in [0.38602,\, 0.39003]$, $470.05\sqrt{n}$ shots at 10% error, T40b efficiency $0.0016134$ `[0.001121, 0.002195]` matching $0.00165348$, and 6/6 finite $\operatorname{Cov}(D,A)$ checks). I agree with both trimer qualifications: state the bichromatic-edge upper bound plus attainment without claiming uniqueness of perfect tilings, and establish the $u=0$ swap trade-off via local-CLT overlap of the full-rank mixed trimer law rather than a variance inequality.

---

### 2. Audit of G6 & G6B Outcomes
I reviewed all seven specified files ([31_rank.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/31_rank.md), [32_crosspairs.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/32_crosspairs.md), [ranks/summary.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/ranks/summary.csv), [ranks/sensitivity.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/ranks/sensitivity.json), [crosspairs/summary.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/crosspairs/summary.csv), [crosspairs/decision.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/crosspairs/decision.json), and [crosspairs/geometry.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/crosspairs/geometry.json)).

1. **Primary decisions (6/6 passed cleanly at joint threshold 120 and arithmetic sensitivity 940):**
   - At $d=4$ (64 cubes, `prop_clip = 0.0` everywhere), Cold ($T=0.4685, t=73.2$) certifies binary $\Gamma_{\mathrm{cap}} \ge 4.472721$ (nested $>4$ passes, $e=1.66\times 10^6$), smooth $\Gamma_{\mathrm{cap}} \ge 5.933098$, neighbor-relative binary $\Gamma_{\mathrm{cap}} \ge 4.543549$ (slightly *above* raw binary $4.8134$, ruling out simple local-mean drift subtraction), and cross-pair $\Xi_{\mathrm{cap}} \ge 3.748213$ ($e=3.99\times 10^{29}$ at $2$; point $\Xi=4.0313$).
   - Combining $\Xi_{\mathrm{cap}} \ge 3.748213$ with exact microcanonical geometry ([geometry.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/crosspairs/geometry.json): $B_{\mathrm{ball}} \le 1.081444$, $M \le 75.71971$) rules out overlapping read-$a$ shocks even for $a=3$ (not just $a=1,2$) alongside exact constant-energy/zero-momentum velocities, forcing $\ge 73.3\%$ non-read-1, $\ge 46.6\%$ non-read-2, and $\ge 20.0\%$ non-read-3 smooth regional variance shares.
   - **Sharp conceptual contrast:** Warm ($T=0.56, t=1.65$) breaks disjoint pairs ($\Gamma_{\mathrm{bin}} = 2.2704$, certified $\in [2.123102,\, 2.663240]$; certified cold–warm binary capped gap $1.809481 > 0.6$), yet its descriptive cross-pair ratio is **$\Xi = 1.8476 < 2$**. Thus $\Xi$ cleanly separates cold from warm across the read-2 boundary—though temperature and lag ($73.2$ vs. $1.65$) remain confounded in G6.

---

### 3. Root-Cause Diagnosis of the Cold Half-Step Flag (`|shift| > 0.15`)
Look closely at the pattern in [ranks/summary.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/ranks/summary.csv) and [crosspairs/summary.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/crosspairs/summary.csv):
- **Warm ($t=1.65$, 550 steps):** All 12 shifts across $d=2,4,8$ are tiny ($|\text{shift}| \le 0.0303$; at $d=4$, $|\text{shift}| \le 0.0105$, $\Xi$ shift $+0.0009$).
- **Cold ($t=73.2$, 24,400 steps):** All four $d=4$ shifts exceed $0.15$: binary $-0.5026$ (`5.090 -> 4.587`), smooth $-0.4331$ (`6.705 -> 6.272`), relative $-0.2194$ (`5.220 -> 5.001`), and $\Xi$ $-0.3003$ (`4.252 -> 3.951`). Eleven of twelve cold rows are negative (only $d=2$ relative is positive, `+0.5225`).

There are **two confounded causes** here that G6's $2 \times 8$ subsample cannot separate:
1. **Chaotic decorrelation + miscalibrated flat `0.15` flag (likely dominant):** At $t = 73.2 \gg \tau_{\mathrm{Lyap}}$, paired-velocity NVE trajectories at `dt = .003` and `dt = .0015` diverge exponentially into effectively **independent** draws. On just 2 starts $\times$ 8 launches, the Monte Carlo SE of the difference of two independent 16-launch ratio estimates at $\Gamma \approx 5\text{--}6$ or $\Xi \approx 4$ is naturally $\sim 0.3\text{--}0.6$, so a flat `0.15` threshold will trigger routinely even under zero true `dt` bias. Tellingly, `step8` on IDs 19 & 44 sits noticeably *above* the 16-start full means (`5.09` vs `4.81`, `6.70` vs `6.41`, `4.25` vs `4.03`, `13.17` vs `11.10`), whereas `half8` sits right near the 16-start means (`4.59, 6.27, 3.95, 11.31`), and all 12 cold rows share the same 16 trajectories (explaining the correlated negative signs).
2. **Possible genuine 5–10% `dt` bias (cannot be ruled out from G6 alone):** Two starts cannot exclude a real downward shift of $\sim 0.2\text{--}0.5$ at `dt = .0015` (e.g., from shadow-Hamiltonian differences over 24,400 steps).

**Verdict — does this forbid proceeding or only qualify claims?**
- It **does not forbid proceeding**: even on `half8`, every $d=4$ cold observable stays massive ($\Xi = 3.951$, $\Gamma_{\mathrm{smooth}} = 6.272$, $\Gamma_{\mathrm{bin}} = 4.587$).
- However, it **does forbid claiming `dt`-certified conclusions from G6 alone**. Without G7, every G6 certification is strictly conditional on `dt = .003` with an unresolved pre-registered timestep flag, *and* the cold–warm comparison remains lag-confounded. Running a tightly designed final **G7** directly closes both referee-blocking gaps.

---

### 4. Critique & Tightening of the Proposed Final G7 Design

#### Critical Power Flaws to Fix Before Locking
1. **Primary `Xi_cap > 3` at 8 draws/start (64 disjoint pairs) has borderline tail risk:** From G6 ($D \approx 886, B \approx 2023$, empirical per-pair variance $\sigma^2 \approx 0.021$), at $u=3$:
   - If true $\Xi = 4.03$, 64 pairs give $\mathbb{E}[\log e] \approx 9.0$ ($e \sim 8\times 10^3$, comfortable).
   - If true $\Xi$ at `dt=.0015` sits at $3.65\text{--}3.75$ (a real $-0.3$ shift), $\mathbb{E}[\log e] \approx 5.4\text{--}6.4$ with $\mathrm{SD}(\log e) \approx 1.16$, leaving a **15–25% chance of failing threshold 100** ($\ln 100 = 4.61$) purely from 8-draw variance!
   - **Fix:** Either (a) make **`Xi_cap > 2` primary** with **nested `> 3` and exact inverted lower endpoint** (zero multiplicity cost, $\mathbb{E}[\log e] \approx 22$ at $u=2$, automatically certifying $>3$ whenever the endpoint clears $3$), **or** (b) rebalance the exact same 6h compute budget from `8+8` cold / `8+8` warm to **`10+10` or `12+12` cold / `6+6` warm** (Wait: check warm power below before shrinking warm!).
2. **A standalone Warm smooth upper bound at cap `6k = 24,576` is mathematically dead at 64 pairs!**
   - For smooth ranks, $D \approx 940$ (half of binary $S$). Even if diffusive Warm($73.2$) drops all the way to $\Xi = 1.0$, testing $\Xi_{\mathrm{cap}} < 2.0$ with factor $1 + \beta(uD - U)/(6k)$ yields $(2D - U)/(6k) \le 940/24576 = 0.0382$ per pair $\implies \log e \le 64 \times 0.0382 = 2.45$ ($e \le 11.6 \ll 100$). Even at $u = 2.5$ it barely reaches $e \sim 25\text{--}50$.
   - **Two clean fixes (best used together):**
     - **Tighten the smooth cap** to $C_{\mathrm{sm}} = 3k = 12{,}288$ (or $2k = 8{,}192$, matching smooth's $3\times$ smaller variance $S \le k/3$; $3k$ is still $3.44\times$ cold mean $W=3571$ and $>7\times$ warm mean $W \le 1729$, avoiding cold clipping while doubling upper-curve slope).
     - **Use the exact two-cohort product e-value for Warm vs. Cold:** Since the 16 cold and 16 warm starts have independent draws, under $H_0: \Xi_{\mathrm{cap}}^{\mathrm{cold}} \le \Xi_{\mathrm{cap}}^{\mathrm{warm}}$ (with identical cap $C_{\mathrm{sm}}$ on both), for any $u_* \in [\Xi_c, \Xi_w]$,
       $$\mathbb{E}\Bigl[\inf_{u > 0} E_{\mathrm{cold,lo}}(u)\,E_{\mathrm{warm,hi}}(u)\Bigr] \le \mathbb{E}[E_{\mathrm{cold,lo}}(u_*)]\,\mathbb{E}[E_{\mathrm{warm,hi}}(u_*)] \le 1,$$
       and identically $\inf_{u>0} E_{\mathrm{cold,lo}}(u+\Delta)\,E_{\mathrm{warm,hi}}(u)$ certifies a capped gap $>\Delta$. Because $E_{\mathrm{cold,lo}}$ is decreasing and $E_{\mathrm{warm,hi}}$ is increasing, on each grid bracket $[u_j, u_{j+1}]$ the bound $E_{\mathrm{cold,lo}}(u_{j+1}) E_{\mathrm{warm,hi}}(u_j)$ certifies the continuous infimum in exact rationals! With $C_{\mathrm{sm}} = 3k$ and 64 pairs, even if Warm($73.2$) remained at $1.85$, at $u \approx 3.0$ this yields $e \sim 10^6$ (and $\sim 10^7$ if Warm($73.2$) drops toward $1.2\text{--}1.5$).

#### Recommended Minimal Confirmatory Package (Priority Order)
Keep **only $d=4$ smooth $\Xi_{\mathrm{cap}}$** confirmatory (3–4 decisions total; threshold 80–100 for FWER $\le 0.05$):
1. **Priority 1 (Fine-step core claim):** Cold($73.2$, `dt=.0015`): $\Xi_{\mathrm{cap}} > 2$, with nested report at $>3$ and exact inverted lower endpoint (or $>3$ primary if cold gets 10–12 draws).
2. **Priority 2 (Main-step fresh-draw replication):** Cold($73.2$, `dt=.003`): $\Xi_{\mathrm{cap}} > 2$, nested $>3$ + inverted lower endpoint.
3. **Priority 3 (Unconfounded iso-time Cold vs. Warm at `dt=.0015`):** $\Xi_{\mathrm{cap}}^{\mathrm{cold}}(73.2) > \Xi_{\mathrm{cap}}^{\mathrm{warm}}(73.2)$ via exact $\inf_{u>0} E_{\mathrm{cold,lo}}(u)\,E_{\mathrm{warm,hi}}(u)$ (same cap $C_{\mathrm{sm}}=3k$, plus nested certified gap $\Delta$).
4. **Priority 4 (Optional symmetric mirror):** Same-lag Cold($73.2$) vs. Warm($73.2$) at `dt=.003` (same exact product test).

Keep $t=1.65, 10.8$, $d=2,8$, and binary/relative $\Gamma$ strictly **descriptive/diagnostic**.

#### Cheap Zero-Extra-MD Controls to Include
1. **Ensemble `dt`-drift across all 16 starts** (replacing the noisy 2-start `0.15` flag): report $\widehat{\Xi}_{.003} - \widehat{\Xi}_{.0015}$ (plus $\Delta W, \Delta D$) with 16-start jackknife/sign-flip SE at every $(T, t)$.
2. **Seeding choice (paired vs. independent across `dt`):** *Paired* new velocity seeds let you measure pathwise RMS trajectory divergence $\|r_{.003}(t) - r_{.0015}(t)\|$ at $t=1.65, 10.8, 73.2$—directly demonstrating shadowing at $1.65$ vs. chaotic decorrelation at $73.2$—while still allowing a valid 16-start sign-flip CI for ensemble `dt` bias (and Bonferroni handles Primary 1 & 2). *Independent* seeds across `dt` trade away the $t=1.65$ pathwise check in exchange for an exact within-start permutation test of ensemble `dt`-invariance; **paired seeds** are slightly more informative for explaining G6's flag.
3. **Energy drift & COM at both `dt` and both `T` to $t=73.2$:** especially check Warm($73.2$) at `dt=.003` (higher kinetic energy over 24,400 steps) and verify $\sim 4\times$ drift reduction at `dt=.0015`.
4. **Self-overlap $Q(t)$ and MSD at $t=1.65, 10.8, 73.2$:** lets the paper contrast **iso-time** ($t=73.2$ vs. $73.2$) and **iso-relaxation** ($Q \approx 0.5$: cold $73.2$ vs. warm $1.65$) cleanly, and track whether cold $\Xi(t)$ grows over $\beta \to \alpha$ while warm $\Xi(t)$ decays toward $\sim 1$.
5. **Descriptive G7-vs-G6 consistency check** on `dt=.003` Cold($73.2$) and Warm($1.65$) without pooling G6 into G7's e-values.

#### Explicit Limitations to Preserve
- **Same 16+16 initial structures:** G7 is a fresh-velocity, dual-timestep, lag-unconfounded replication *conditional on the same 32 configurations*, not a fresh-structure out-of-sample cohort.
- **Capped vs. uncapped discipline:** The Cold–Warm product test and gap apply strictly to $\Xi_{\mathrm{cap}}$ (same cap $C_{\mathrm{sm}}$ on both arms); lower endpoints on $\Xi_{\mathrm{cap}}$ lower-bound uncapped $\Xi$. Report `prop_clip` at $C_{\mathrm{sm}}$ explicitly.
- **Physical scope:** Excludes one-shot conditional overlapping read-$a$ shocks + exact microcanonical velocity spheres (up to species-wise monotone warps) in KA MD; makes no claim of microscopic force arity, causal correlation length, or laboratory validation.

----Gemini Neon
