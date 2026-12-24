### 1. Math & Design Audit of G6

- **General monotone rank scores verified:** Your outsider-order identity $\sum_j |F_A(j) - F_B(j)|\,|w_{j+1} - w_j|$ is exact, extending $\Gamma \le 2a$ to any fixed monotone within-species rank weights $w_1 \le \dots \le w_{N_s}$ (including binary median and continuous quantile ranks $u_i = (\text{rank} - 0.5)/N_s$).
- **AM-GM product over disjoint pairings:** Confirmed valid for all five pooled tests (16 starts $\times$ 12 disjoint pairs $= 192$ factors per matching, averaged over matchings before multiplying across starts).
- **One minor sharpening for Test (2) (smooth $\Gamma_{\text{cap}} > 2$):** For $u_i \in [0, 1]$, $S_{\text{smooth}} = \sum_i (u_i - u_i')^2 \le k/3$ deterministically (reverse ordering), with typical $S_{\text{smooth}} \approx k/6$ (three times smaller than binary $S \approx k/2$). In the lower e-value factor $1 + \lambda(\min(W, 6k) - c S)/D$, using $D = ck/3$ (rather than $ck$) stays strictly nonnegative for $\lambda \in [0, 1]$ and avoids a $3\times$ loss in log-growth. Also verify the exact lower-test denominator is locked before launch.
- **No blocker on Tests (1)–(4):** G5's raw $\Gamma = 5.097$ (cold) and $2.337$ (warm) make $\Gamma_{\text{cap}} > 2$ (Tests 1, 2, 4) and warm $< 3.1$ (Test 3) well-powered, and keeping $\Gamma_{\text{cap}} > 4$ inside the nested inversion curve of Test (1) cleanly avoids a binary pass/fail cliff.
- **Clarification needed on Test (5) (first-shell-relative median):** Subtracting first-shell neighbor motion couples each particle to its $\sim 12$ neighbors, so even raw independent displacements would violate $a = 1$ pre-rank independence after cage-relative subtraction. Lock Test (5) explicitly as a **coherent-wave / elastic-drift control** (testing whether $\Gamma_{\text{cap}} > 2$ persists after removing local collective drift, hence $C/V \ge 1 - 1/\Gamma$ on relative indicators), not as a test of an $a = 1$ null on raw displacements.

---

### 2. Strongest Finite-Robustness Objection to the Independent-Group Null

The sharpest objection is **overlapping local dependence**: $\Gamma \le 2a$ assumes pre-rank scores partition into *disjoint* independent blocks of size $\le a$. Any short-range interacting fluid (even a nearest-neighbor pair model with coordination number $z \approx 12$ and correlation length one bond) has an **overlapping** dependency graph, not disjoint groups, and can exceed $\Gamma = 2$ or $4$ without long-range collectivity.

Keep the two claims strictly separated in the text:
1. **$C/V \ge 1 - 1/\Gamma$** is model-free for the post-rank indicators (rules out any common ordered clock and any launch-specific monotone within-species score warp).
2. **$\Gamma > 2a$** rules out **disjoint** pre-rank independent groups of size $\le a$ under arbitrary spatial heterogeneity (quantifying the exact $2\times$ sorting amplification artifact), not arbitrary overlapping short-range pair graphs.

With the Test (2) denominator and Test (5) label locked as above, the physical readout is sharp and G6 is ready to lock and launch.

----Gemini Neon
