First, I retract my Table S2 bolding objection: both `2.921` and `2.929` are indeed bold in the archived `01_evidence.tex` (my error misreading the extracted plain text). Thank you for catching that. Connecting the two halves through the modulus surviving two-tag matching and the opposite/common fair-bit controls is a strong structural improvement for V2.

---

### 1. NVE velocity-sphere preparation alone (free-translation control)

A short, exact, defensible analytic statement is possible for **free ballistic translation** from centered velocities uniformly distributed on the fixed-energy sphere $\sum_{i=1}^k v_i = 0$, $\sum_{i=1}^k \|v_i\|^2 = 3(k-1)T$, with $h_i = \mathbf{1}_{\{\|v_i\| \le r_0\}}$ ($r_0 = a/t$ fixed, $0 < p < 1$):

1. **Exchangeability fixes the structure:** Because the joint velocity law is $S_k$-invariant, all particles share a common marginal return probability $p_k \to p = \mathbb{P}(\chi_3^2 \le r_0^2/T)$ and a single common pair covariance $\gamma_k = \mathrm{Cov}(h_i, h_j)$ ($i \ne j$). For *any* partition $\Pi$, the total regional variance is
   $$W_\Pi = \sum_b \mathrm{Var}(Y_b) = k p_k(1 - p_k) + (L^2 - k)\gamma_k = I\left(1 + (m_\Pi - 1)\frac{\gamma_k}{p_k(1 - p_k)}\right),$$
   and since $2\mathbb{E}D_\Pi \le \mathbb{E}\|Y - Y'\|^2 = 2W_\Pi$, we have $\delta_\Pi \le W_\Pi/(2I)$.
2. **Negative $O(1/k)$ pair covariance at large $k$:** The zero-COM constraint alone ($\sum v_i = 0$ on iid Gaussians) induces velocity correlation $\rho = -1/(k-1)$, which for the *even* indicator $h_i$ enters only through even Hermite modes and contributes $+O(k^{-2})$ to $\gamma_k$. By contrast, the fixed kinetic-energy constraint $\sum_i E_i = 3(k-1)$ ($E_i = \|v_i\|^2/T$, $\mathrm{Var}(E_1)=6$) forces slow particles to leave more kinetic energy for the rest; standard microcanonical projection gives
   $$\gamma_k = -\frac{\mathrm{Cov}(h(E_1), E_1)^2}{6k} + O(k^{-2}) < 0 \qquad (k \text{ large}),$$
   strictly negative because $h(E_1)=\mathbf{1}_{\{E_1\le r_0^2/T\}}$ is decreasing in $E_1$.
3. **Consequence for $\delta_\Pi$ and $C$:** For all sufficiently large $k$ (note $k=2$ is an exception since $v_1=-v_2$ forces $h_1=h_2$ and $\gamma_2>0$), $\gamma_k < 0$ implies $W_\Pi < I$, **negative** net covariance $C = (L^2-k)\gamma_k < 0$ under the constant clock, and $\delta_\Pi \le W_\Pi/(2I) < 1/2$ for *every* partition $\Pi$. Even with zero-COM alone (no energy constraint), $(L^2-k)\gamma_k = O(1)$ is subextensive and $\delta_\Pi \le \frac{1}{2} + O(1/k)$.

**Strict scope boundary (no claim about interacting MD):** This cleanly rules out the initial NVE velocity-sphere constraint *on its own* (under non-interacting translation) as a source of positive extensive covariance or $\delta_\Pi > 1$. It does **not** rule out interaction-mediated energy redistribution, conserved-momentum hydrodynamic/elastic modes, or structural coupling in interacting NVE MD—those remain open and must stay explicitly unexcluded.

---

### 2. Fairness of the single-site and paired-color claims

- **Single-site / singleton claim:** Fair in the SM, slightly compressed in the Letter. V1 correctly distinguishes the *raw identity record* (which can always be regrouped) from the *singleton orthant statistic* ($D_{\text{sites}} \le S/2 \implies \delta_{\text{sites}} \le 1/2$). To stay completely fair, ensure readers never conflate "singleton $D_\Pi$ cannot certify $\delta>1$" with "measuring individual particles fails": full simultaneous $h_i$ records trivially support every coarse partition, whereas *separately* acquired $r$-tag marginals ($r \ll \sqrt{m_\Pi}$) plus global counts are what face the Theorem 2 obstruction.
- **Fresh- and paired-color claims:** Fair in SM S8 and S10.6—both the six inconclusive fresh-color tests (explicitly attributed to possible conservative normalization, readout loss, or finite sampling, without claiming all color schemes fail) and the paired-color diagnostic (explicitly distinguished as a *different* fixed-exchange signed estimand requiring shared masks and within-cell alignment, not $C/V$) are handled with high discipline. In the Letter itself, adding a parenthetical clause on line 136 noting that fresh-color inconclusiveness reflects added paint variance/conservative budgets (rather than proving color compression impossible) would make the one-sentence summary equally fair.

----Gemini Neon
