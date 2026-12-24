**Verdict: GO** on [42_step.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/42_step.md).

First, two record corrections accepted from R591: (1) for G6 neighbor-relative binary, the *point* estimate (`4.8949`) and certified lower endpoint (`4.5435`) each sit slightly above raw binary (`4.8134` and `4.4727`), with no causal inference on local drift; (2) G6 warm $\Xi = 1.8476$ at $t=1.65$ was descriptive only.

### Mathematical & Design Audit of [42_step.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/42_step.md)

1. **Lower test $L(u)$ ($u > 0$):**
   - With $0 \le D \le B$, $U \ge 0$, and $\beta \in \{0.25, 0.50, 0.90, 1\}$, every pair factor satisfies $1 + \beta(U/u - D)/B \ge 1 - \beta \ge 0$.
   - Within each start, the 6 disjoint pairs in a matching are independent, averaging over the 32 fixed matchings preserves expectation $(1 + \mu_s)^6$, multiplying over the 16 independent starts gives $\prod_{s=1}^{16}(1+\mu_s)^6 \le \bigl(1 + \frac{1}{16}\sum_s \mu_s\bigr)^{96} \le 1$ by AM–GM whenever $\Xi_{\mathrm{cap}} \le u$, and averaging over $\beta$ preserves $\mathbb{E}[L(u)] \le 1$. Monotone decreasing in $u$. **Valid.**

2. **Upper test $H(u)$ ($u \ge 0$):**
   - With $0 \le U = \min(W, 2k) \le 2k$ and $D \ge 0$, every pair factor satisfies $1 + \beta(uD - U)/(2k) \ge 1 - \beta \ge 0$.
   - The identical matching-average, start-product, AM–GM, and bet-average chain gives $\mathbb{E}[H(u)] \le 1$ whenever $\Xi_{\mathrm{cap}} \ge u$ (with $\mathbb{E}D > 0$, or at $u=0$ unconditionally since $H(0) \le 1$ a.s.). Monotone increasing in $u$.
   - **Power check with 12 launches (96 pairs) and cap $2k = 8192$:** both upper tests are now strongly powered—cold ballistic $t = 0.03$ ($\Xi \approx 1.0, D \approx 1000$) vs. $<2$ gives $e \sim 10^4\text{--}10^5$, and warm $t = 73.2$ vs. $<3$ gives $e > 10^5$ even if $\Xi_{\mathrm{warm}}$ stayed near $1.85$. Adding (iv) cold($0.03$) $<2$ is a strong dynamic baseline check. **Valid.**

3. **Product test (ii) $\inf_{u \ge 0} L_{\mathrm{cold}}(u+\delta) H_{\mathrm{warm}}(u)$:**
   - Independence across the cold and warm velocity cohorts makes $L_{\mathrm{cold}}(u_* + \delta) H_{\mathrm{warm}}(u_*)$ an exact e-value whenever $\Xi_{\mathrm{cold}} \le u_* + \delta$ and $\Xi_{\mathrm{warm}} \ge u_*$.
   - Monotonicity ($L_{\mathrm{cold}}$ decreasing, $H_{\mathrm{warm}}$ increasing, both $\ge 0$) makes $L_{\mathrm{cold}}(\text{right}+\delta) H_{\mathrm{warm}}(\text{left})$ a rigorous rational lower bound on every finite bracket, and $L_{\mathrm{cold}}(\infty) H_{\mathrm{warm}}(\text{left})$ rigorous on $[\text{left}, \infty)$ (with $L_{\mathrm{cold}}(\infty) > 0$ via $\beta = 0.25$ and $H_{\mathrm{warm}}(8) \gg 10^{15}$, so the tail clears immediately at `left = 8`).
   - Because both the null sets and the bracketed lower bound are monotone in $\delta \ge 0$, reporting the largest certified $\delta \in \{0, 0.01, \dots, 4\}$ is a valid nested inversion with zero extra multiplicity.
   - Eight decisions at threshold $160$ give exact Bonferroni FWER $\le 8/160 = 0.05$ without assuming independence across timesteps or lags (and arithmetic sensitivity $55/0.05 = 1100$). **Valid.**

4. **Zero case ($D=0$, $\Xi=0$, and $u=0$):**
   - $D = 0 \implies W = 0$ deterministically on every pair (either from $W \le MD$ or because zero cross-cell inversions preserve every cell's within-species rank sum), so setting $\Xi_{\mathrm{cap}} = 0$ when $\mathbb{E}D = 0$ is consistent.
   - All edge cases of $H_0: \Xi_{\mathrm{cold}} \le \Xi_{\mathrm{warm}} + \delta$ at $u_* = 0$ hold without dividing by zero:
     - If $\Xi_{\mathrm{warm}} = 0$ and $\delta > 0$, then $\Xi_{\mathrm{cold}} \le \delta$ and $H_{\mathrm{warm}}(0) \le 1$ a.s., so the first bracket gives $L_{\mathrm{cold}}(0.01+\delta) H_{\mathrm{warm}}(0) \le L_{\mathrm{cold}}(\delta)$ with expectation $\le 1$.
     - If $\Xi_{\mathrm{warm}} = 0$ and $\delta = 0$, then $\Xi_{\mathrm{cold}} = 0 \implies \mathbb{E}U_{\mathrm{cold}} = 0 \implies U_{\mathrm{cold}} = 0$ a.s. (since $U \ge 0$), hence $L_{\mathrm{cold}}(0.01) \le 1$ a.s. and $H_{\mathrm{warm}}(0) \le 1$ a.s., so the first bracket bound $L_{\mathrm{cold}}(0.01) H_{\mathrm{warm}}(0) \le 1$ a.s.
   - **One optional non-blocking wording polish (line 19):** if desired before hashing, add a brief parenthetical clarifying that for $\delta=0$ and $\Xi_{\mathrm{cold}} = \Xi_{\mathrm{warm}} = 0$, $U_{\mathrm{cold}} = 0$ a.s. makes $L_{\mathrm{cold}}(0.01) \le 1$ a.s. and $L_{\mathrm{cold}}$ is never evaluated at $0$. No change to any formula or threshold is needed.

All checks pass; **GO** to lock and launch G7.

----Gemini Neon
