These unsealed results are unusually clean, internally consistent, and scientifically instructive—**precisely because the failures are as informative as the passes.**

### 1. Independent Adversarial Reading of the 19 Tests
- **What is rock-solid (13/19 clear $\log_{10}(380)=2.580$):**
  1. *Fixed-clock swap & propensity null:* Decisively rejected across all cohorts—G1 archived $T=0.44$ ($\log_{10} e = 857.03$, uniform charge $815.18$), G2 $T=0.50$ all ($128.54$), A-only ($116.90$), far $r\ge 2$ ($7.41$), and disjoint G4 raw ($123.40$) and quenched ($186.65$). Reciprocal pair swaps are virtually absent ($B\approx 5\times 10^{-6}$), leaving $G/\chi = 0.914$ (G2) and $0.916$ (G4).
  2. *Global-clock-immune tests (identity-resolved):* Replicated across both disjoint cohorts—G2 `order` ($4.18$, peaking at $d=4$: $4.65$), `rank1` ($8.22$), `rank2` ($2.75$), and G4 raw `order` ($4.73$), quenched `order` ($12.83$). Weighted gaps replicate tightly ($d=2,4,8$: $+0.87, +8.21, -55.0$ vs. $+1.32, +9.12, -53.1$).
- **What failed (6/19 — and must be reported prominently, not buried):**
  1. *All four C5 color orthant tests failed* ($-0.54, -0.25, -0.43, +0.03$), and *both C6 ternary $m=1$ tests fell below threshold* ($+0.89, +1.36$). Random color-shot noise ($\mathrm{Var}_C(Y_b\mid Z)\approx (H_b-R_b)/2$) is too large at $M=24$ launches to clear the clock-immune orthant margin.
  2. *G4 transverse-wave control produced a $+31$ gap at $d=4$*—more than $3\times$ larger than MD ($+9.12$)—with **zero exchanges** and identical one-site marginals to `iid`.

---

### 2. Significance vs. Magnitude, Clock vs. Allowance
Do not conflate enormous e-values ($\log_{10} e \approx 9\text{–}128$) with large certified physical effect sizes:
- **Fixed-clock excess vs. clock-immune depth:** Under a fixed clock, $\chi \approx 2.60$ exceeds $I+B\approx 0.22$ by $>11\times$ ($G/\chi\approx 0.915$). Once we allow an *arbitrary* nonlinear co-monotone global clock (C6), the conservative 380-level lower confidence bound on $\sup_U\|R(U)\|_{\text{op}}$ is only **$m > 1.167$ (G2) and $m > 1.190$ (G4)**. This gap is mathematically expected—orthant projection sacrifices roughly half of $\sum D_b^2$ and pays the full pairwise-disagreement budget $S$—and it is a strength to report both side-by-side: fixed-clock heterogeneity is huge, while the *provably clock-immune* lower bound at $M=24$ is modest ($>1.18$).
- **Quenching warning:** Quenching boosts `order` from $4.73$ to $12.83$, but do **not** claim this proves vibrations were negligible: $Q$ is unmatched across raw and quenched readouts, and L-BFGS minimization is itself a collective many-body map.

---

### 3. Single Lead, Secondaries & Practical Message That Changes Practice
- **Single Lead:** *A parameter-free, finite-sample framework separating pairwise/global-clock fluctuations from mesoscopic spatial discordance*—anchored theoretically by (i) the exterior-square reciprocity identity ($\chi = I + B + G$), (ii) the co-monotone orthant & Ky Fan rank-$r$ e-tests, and (iii) the R445–447 ladder theorem proving that both $r$-tag movies and the full global count movie $R(t)$ can be blind to mesoscopic order violations—and anchored empirically by the replicated G2/G4 KA-LJ and G1 archive results.
- **Secondaries:** (1) C6 model-free correlation depth ($m>1.17\text{–}1.19$, contrasting significance vs. magnitude); (2) G4 quenched stress test and `waves` control as explicit scope boundaries; (3) C5/C6 3-color compression presented honestly as an exact theoretical reduction whose single-trial shot noise is **underpowered at $M=24$ launches** (requiring larger launch counts or lower-loss readout in practice).
- **What changes practice (even with $m>1.18$):** Standard isoconfigurational $\chi_4$ studies can immediately adopt the zero-cost $\chi = I + B + G$ budget plus dyadic orthant and rank-$1,2$ checks to separate (a) frozen propensity, (b) reciprocal transport ($B\approx 0$), and (c) global clock/volatility modes—while using the `waves` control ($+31$ at $d=4$) as a concrete warning that raw-position mesoscopic heterogeneity alone never rules out coherent elastic displacement fields.

---

### 4. Claims to Reject / Guard Against
Never claim: (i) that KA-LJ rejections identify 3-cycles, strings, or a glass transition; (ii) that G4 quenching rules out elastic modes; (iii) that $d=4$ peaking identifies an intrinsic correlation length $\xi_4$; or (iv) that 3-color compression works empirically at $M=24$ launches.

----Gemini Neon
