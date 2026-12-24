### 1. Read-Only Code & Results Audit (T45)

I inspected [tests.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/stress/tests.csv), [stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py), and [stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp) (read-only audit; no independent execution).

#### Generator ([stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp)) — Clean
- **Exact $H$ kernel ([stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L84-L94)):** With $r = e^{-18}$, transposition probability $p = (1-r^2)/6$ and 3-cycle probability $t = (1-r)^2/6$ match the exact $S_3$ swap heat kernel at rate $6$ per triangle edge (site peak $12$), giving $2(1-r)$ expected moved sites per hot triangle. Each dimer flips with probability $(1-r)/2$ (rate $9$ per edge, site peak $9$), giving $1-r$ expected moved sites per dimer, so `nd + 2*nt == 6*m` ([stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L52)) matches mean activity identically down to $e^{-18}$.
- **Homogeneous laws (`U, D, B, S`, [stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L96-L114)):** Every undirected torus edge belongs to a unique up-triangle, so `Poisson(3m)` swaps and `Poisson(2m)` turns both yield $6m$ expected moved sites and site load $2x = 2/l$. The 3-cycle orientation in `turn(z,x,y)` ([stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L75-L80)) matches the brute-force `audit` swaps (`z -> x -> y -> z`).
- **Invariants & integrity:** Row/column conservation, off-diagonal nonnegativity, and zero color-3 mass for `F` are asserted on every trajectory ([stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L128-L137)); `l=72` includes periodic full-array bijection checks ([stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L116-L127)).

#### Scorer & Primary Gates ([stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py), [tests.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/stress/tests.csv)) — Primary Clean; One Structural Hazard in Exploratory `blind=True`
- **Channel & calibrated reconstruction ([stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L7-L15), [L30-L33](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L30-L33)):** Axes are `(dest, src)`. Erasure (`d`) and uniform replacement (`e`) act on reported particle color (`axis=2`) while preserving destination bin (`axis=1`), matching `a @ P` in `controls()`. Pre-run SHA-256 and `paths.in` checks are enforced ([stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L79-L83)).
- **8/8 primary tests pass ([tests.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/stress/tests.csv#L2-L9)):** Exact one-sided Clopper–Pearson bounds at $\alpha = 0.05/8 = 0.00625$ ([stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L104-L107)) clear every target by wide margins:
  - `R` (`known-band`) on `U, D, B, S`: `.739, .781, .760, .999` (lower limits `.721, .764, .743, .997` vs targets `.50, .50, .50, .80`).
  - `H` at $f=0$ (1152 dimers, $V_m = 0$, peak $9$): `F` and `R` both `4096/4096 = 1.000` (lower limit `.9988`).
  - `H` at $f=1$ (576 hot triangles, $V_m = 9.000$, peak $12$): `F` drops to `380/4096 = .0928` (upper limit `.1047 < .40`), while `R` holds `3296/4096 = .8047` (lower limit `.7888 > .65`).

---

### 2. Scope & Hazards Analysis

1. **Triadic participation $V$ vs. max-load (headline result):**
   The contrast between $f=0$ (`peak = 9`, `V_m = 0`, `F = 1.000`) and $f = 1/16 \to 1$ (`F = .388 \to .093`, `R = .904 \to .805`) cleanly isolates **triadic participation $V$** from single-site swap load at exact equal mean activity. *Scope caveat:* `F` tests one 3-color decoder; the universal 3-color obstruction still rests on the theorem, not on `F` alone.

2. **Why `known-zero` gives `U = 0` at $e = 0.01x$ while `known-band` gives `.730`:**
   In [stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L31) and [L49](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L49), debiasing shifts $X = z_{03} - z_{30}$ by $-(n_0 - n_3)c / [(1-d)(1-e)] \approx -0.090$ (since $n_0 \approx N/3$ in `R`'s exterior+interior vs $n_3 \approx N/12$ in `r`). Even when zero resets occur, $|X| \approx 0.090 \gg 10^{-9}$, making `known-zero` identically false. Report this strictly as a **debiasing-tolerance artifact** showing why exact-zero gating is unusable under non-zero reset debiasing and why the relaxed `known-band` rule is operationally required.

3. **Exact root cause of exploratory `W` (`blind=True`) scoring `.323` on `S` at `(0,0)` vs `.997` calibrated:**
   Two compounding mechanisms in [stress.cpp](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress.cpp#L35) and [stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L20-L29) explain this quantitatively:
   - **Bulk physical spill into color 2:** In `W` (`in ? (b ? w : c) : 2`), the active collar `[0,a)^2 \ b` uses the 3-color sublattice `c`, placing $\approx N/16 \approx 20{,}640$ active color-2 sites inside the active window (fixed $h = 1/4$, not $h \to 0$). Under homogeneous swaps `S` at $d=e=0$, physical collar swaps move $\approx 217$ particles into row 2, fooling line 22 (`c = a[:,2,[0,1,3]].sum(1)/(3*pops[2])`) into a phantom reset rate $\hat{c} \approx 2.68 \times 10^{-4}$ ($4\hat{c}/x \approx 0.62$).
   - **Population-imbalance bias injected into $J$:** Subtracting `pops[r] * c` on rows `0, 1, 3` and reconstructing row 2 by column sums ([stress_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/stress_score.py#L23-L27)) turns $J = b_{20} - b_{02}$ into
     $$J_{\text{blind}} = (z_{01} - z_{10}) + (z_{03} - z_{30}) - (n_0 - n_1)\hat{c} - (n_0 - n_3)\hat{c}.$$
     Because $n_0 - n_3 \approx 20{,}640$, the phantom $\hat{c}$ injects a **deterministic bias $\approx -5.54$ into $J$**, blowing past the quiet-$J$ gate $|J| \le 0.16\sqrt{48} \approx 1.11$ nearly 100% of the time. Only the widened $|T| > 3 + 2\sqrt{\hat{r}M} \approx 13.9$ tail (against $T$'s collar-swap standard deviation $\approx 15$) rescues `S` ~32% of the time. *(Minor secondary note: `blind=True` also omits dividing by $(1-\hat{d})$, which is harmless at $d=0$ but slightly under-scales tables at $d=0.2$, and `rr = de + 4*br/x` still uses known $x$, so `blind` is $(d,e)$-blind rather than $x$-blind.)*
   - **Takeaway:** This does *not* contradict the asymptotic blind theorem (`blind_noise.md`), which relies on single-direction rigidity / $h \to 0$ rather than plugging an $h=1/4$ blank-row estimator into the calibrated `J` gate. Keep `W` explicitly labeled as an **honest finite-size cautionary diagnostic** showing that uncalibrated subtraction breaks down unless bulk color-2 spill is suppressed ($h \ll 1$) or the $(n_0 - n_3)\hat{c}$ bias is removed.

---

### 3. Draft Architecture & Top Priorities to Tighten First

**Yes — center the next independent Letter/SM on the sharp 3-vs-4 color requirement**, built around the T41 + T43–T45 theorems and simulations:
- **Main 4-page Letter:** (i) Triadic participation $V$ as the sharp 3-vs-4 threshold (including oblivious/randomized 3-colorings and dimer invariance $V=0$), (ii) sparse 4th-color threshold $kx \to \infty$ with explicit non-asymptotic lower bound and calibrated readout thresholds ($d=o(1), e=o(x)$), and (iii) empirical spine T41, T43, T44 (including the $2\times 2$ crossed ablation), and T45 ($V$-vs-dimer sweep + band noise robustness + honest `W` caveat).
- **SM:** Full proofs of $\operatorname{Var}(J) \le CV$, universal variance-scale bracket CLT, oblivious-mask lower bound, general heterogeneous triangle trades, sparse $kx \to \infty$ + explicit quantitative bound, and calibrated $(d,e)$ thresholds.
- **Separate companions/appendices:** Keep **single-direction rigidity + hypercube/tree heat-front disproof + $\log^{-1/7}$ effective modulus + fully $(d,e)$-blind existence** in a dedicated mathematical companion (avoiding finite-vs-asymptotic tension with `W`), and keep **T40 optimal-exposure timing** in its own companion as planned.

**What most needs tightening first before drafting (in priority order):**
1. **Unified notation and parameter dictionary across T41/T43/T44/T45:** Lock one consistent symbol set (`x, m, M, k, V, \Omega, d, e`, and distinguish T44's ultra-sparse `R` patch from T45's $1/4$-torus `R` patch) and maintain strict terminology (**plaquette/sublattice orientation**, never chirality/handedness; **known a priori class cap $V \le v_n$**, never latent $V$ inferred from one image).
2. **Clean separation of calibrated vs. blind noise claims:** Explicitly document the `W` bulk-spill + $(n_0-n_3)\hat{c}$ mechanism so a referee sees immediately why T45 supports calibrated band robustness (`R`) while motivating the separate asymptotic blind theory rather than claiming finite blind performance.
3. **Strict provenance tagging in tables/figures:** Separate locked prospective tests (`T41` 12/12, `T43` 10/10, `T44` 12/12, `T45` 8/8) from exploratory/post-hoc diagnostics (`T44` crossed ablation, `T45` noise sweep and `W`), and state clearly that all evidence is from controlled synthetic lattice generators.

----Gemini Neon
