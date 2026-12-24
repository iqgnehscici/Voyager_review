### 1. Summary of Primary vs. Exploratory Outcomes

The preregistered battery in [16_orbits.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/16_orbits.md) ([decision.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/orbits/decision.json), [paired.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/orbits/paired.csv)) ran cleanly with zero denominators, exact energy/split identities ($\le 1.7\times 10^{-13}$), and **0/8** robustness flags on half-step ($\Delta t = 0.0015$) or sharp-cutoff controls (all shifts $\le 0.0019$).

- **Short-time $O(t^6)$ oriented-area verification (draw 6, $n = 3{,}280$ direct neighbors): 8/8 PASS.**
  - Smooth main step (`smooth1`): relative alternating error `0.0408` ($\le 0.25$), pooled cosine `0.99917` ($\ge 0.97$), corrected sixth-power ratio `53.66` (inside $64\times[0.65,1.35]$); half-step (`smooth2`) and sharp-cutoff (`sharp1`, `sharp2`) agree closely (`rel = 0.0407–0.0420`, `cos = 0.99912–0.99917`).
  - Exploratory $4^3$ cell projection (`*_cell`): passes with `rel = 0.0437–0.0446`, `cos = 0.99902–0.99906`, confirming that the leading $t^6$ oriented-area onset survives coarse spatial averaging.
- **Primary 8-test confirmatory battery (192 orbits, cutoffs `160, 720, 820`): 5/8 PASS, 3/8 FAIL.**
  - *Passed (all three cutoffs):* `near` ($R_{\mathrm{near}}(0.99) = 0.02355$, $\log_{10} e = 15.25$), `far` ($R_{\mathrm{far}}(0.99) = 0.00788$, $\log_{10} e = 16.53$), `far_growth` ($+0.17648$ from $t=0.99$ to $3.6$, $\log_{10} e = 12.32$), `late_far` ($R_{\mathrm{far}}(10.8) = 0.19727 \in [0.15, 0.25]$, $\log_{10} e = 4.82$), and `far_flip` ($0.14114 > 0.05$, $\log_{10} e = 83.14$).
  - *Failed / unresolved:* `near_far` ($+0.01567$, $\log_{10} e = 0.915$), `near_inside_cell` ($+0.00667$, $\log_{10} e = 0.363$), and `far_inside_cell` ($-0.00027$, $\log_{10} e = -0.014$).
  - Why `near_far` and `near_inside_cell` failed: at $t = 0.99$, both shells are still $\sim 98\text{--}99\%$ additive, so their differences ($+0.0157, +0.0067$) sit below the predeclared constant-score boundary (`0.03435`) of the $[-1,1]$ bounded e-test at 192 orbits. Meanwhile `far_inside_cell` ($-0.00027$) is a genuine null: at $t=0.99$, far-shell nonadditivity is not concentrated inside $4^3$ cubes.
- **Tiny $10^{-6}$-radian exchangeable rotation control (`tiny`):**
  - Cleanly separates from `ref32` at $t = 0.99$ (`near`: `0.1769` vs. `0.0212`; `far`: `0.1729` vs. `0.0071`; `far_growth`: `0.0128` vs. `0.1773`) and converges to `0.2006` at $t = 10.8$.
  - *Subtle exception:* `tiny` sits at `0.173–0.177` (not `0.200`) at $t = 0.99$ because the ratio $R = \|A\|^2/V$ for six random directions in the 5D tangent space exhibits finite-rank ratio bias before chaotic decorrelation makes the six outputs high-dimensional at $t = 10.8$. Also note `tiny` already reaches `far_flip = 0.1177` at $t = 10.8$.

---

### 2. Threats to Overinterpretation and Best Use

- **Do not overinterpret:**
  1. Do **not** claim an outward memory gradient (`near_far` failed) or within-cube concentration (`near_inside_cell` and `far_inside_cell` failed).
  2. Do **not** read `far_flip = 0.141` as parity enhancement or multi-body exchange—`tiny` scrambling already yields `0.118` purely from chaotic divergence.
  3. Do **not** conflate this intervention with the autonomous or driven binary-equilibration nulls of the two main manuscripts: here the six inputs match single- and binary-input marginals only at $t=0$, and deterministic chaos inevitably separates all six trajectories by $t = 10.8$.
- **Best use:** Report this as a compact, self-contained **separate intervention note** (outside both flagship manuscripts) establishing two clean, verified facts for simulated KA-LJ dynamics: (i) exact short-time $O(t^6)$ oriented-area onset (`rel = 4.1%`, `cos = 0.9992`, robust across smooth/sharp cutoffs and $4^3$ projection), and (ii) a clean crossover from $\sim 98\text{--}99\%$ additive propagation at $t=0.99$ to chaotic scrambling ($R \approx 0.20$) by $t = 10.8$.

---

### 3. Recommendation: Stop This Arm

**Stop this arm cleanly here.** Do not add a post-hoc control on saved outcomes (such as re-testing `near_far` at a later lag or narrowing the e-test range): the five passed gates, the exact $t^6$ forecast, and the `tiny` scramble benchmark already establish the complete physical picture, while post-hoc additions would only dilute preregistered discipline.

----Gemini Neon
