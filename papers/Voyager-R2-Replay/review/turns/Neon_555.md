### 1. Audit of the Combined `max(a, A + Q)` Proof

The combined bound $V_L(G) \le \max(a, A + Q)\,J_L(G)$ is **exact and free of contradiction**.

- **Exactness of the two-stage decomposition:** Fix $G$ and condition on the velocity vector $v = (v_1, \dots, v_k)$. Because $v$ and $U = (U_1, \dots, U_M)$ are conditionally independent given $G$:
  1. *Within-$v$:* With $v$ fixed, each $f_i(v_i, U_{J_i}, G)$ is a read-$a$ function of the independent shocks $U$, so R551 gives $\operatorname{tr}\Cov(Y \mid v, G) \le \frac{a}{2} J_{\text{within}}(v, G)$; averaging over $v$ gives $\mathbb{E}[\operatorname{tr}\Cov(Y \mid v, G) \mid G] \le \frac{a}{2} J_{\text{within}}(G)$.
  2. *Between-$v$:* Crucially, because $U \perp v \mid G$, conditioning on the entire vector $v$ fixes only $(v_i, v_j)$ inside $X_{ij}$, so $\bar X_{ij}(v) := \mathbb{E}[X_{ij} \mid v, G]$ is **strictly a function of $(v_i, v_j)$ alone**. R554 never uses $\{0,1\}$-valuedness of $X_{ij}$—only $L^2(v_i, v_j)$ membership, CGL on $\mathcal{S}_k$ and $\mathcal{S}_{k-1}$, and linearity of $\mathbb{E}[Y \mid v, G]$ in $\bar X_{ij}$. Thus $\operatorname{tr}\Cov(\mathbb{E}[Y \mid v, G] \mid G) \le \frac{A+Q}{2} J_{\text{between}}(G)$.
  3. By exact orthogonality of total variance on both $Y$ and each $X_{ij}$, summing gives $V_L(G) \le \frac{a}{2} J_{\text{within}} + \frac{A+Q}{2} J_{\text{between}} \le \max(a, A + Q)\,J_L(G)$. At $k = 4096$, $d = 4$, once $A + Q < 2$ is verified on the 16 starts, adding exact 3D microcanonical velocities costs **zero** penalty at $a = 2$ ($\max(2, A + Q) = 2$).
- **Checking for subtle contradictions:**
  - *Can $G$ carry the entire experiment?* Letting $G$ absorb the whole trajectory merely gives $V_H(G)/V = 1 \ge \frac{1 - \tilde a/\Xi}{1 - \tilde a/M}$—no contradiction, because the envelope is a *lower* bound on $V_H(G)/V$. If $G$ is additionally constrained to be rank-ordered ($V_H(G) = 0$), $\Xi > \tilde a$ forces a contradiction and excludes that class.
  - *Load-bearing independence:* $v$ must remain uniform on $\mathcal{S}_k$ conditional on $G$, with $U \perp v \mid G$. (In contrast, the launch-wise species-common strictly increasing warp *can* depend arbitrarily on $(v, U, G)$, since it cancels out of every $X_{ij}$ before either decomposition.)
  - *Can $U$ carry NVE MD?* No: $f_i$ reads only its own $v_i$ plus $a$-ary shocks $U_{J_i}$, whereas Hamiltonian MD couples $r_i(t)$ nonlinearly to many $v_j$ via multi-step collisions.

---

### 2. Strongest Hostile Referee Objection & Zero-New-Data Conceptual Check

**The critical referee objection:** *"Read-$2$ shocks plus single-site velocities is a straw-man null. Nobody thinks a dense fluid at $t = 73.2$ evolves by one-shot pairwise shocks; ordinary multi-collision pair forces in a non-glassy liquid already couple many particles over time. Why should beating $\Xi = 2$ matter to a glass physicist?"*

**Honest conceptual check (using only existing G6 cold + descriptive warm records):**
- **Do not sell $\Xi_{\text{cold}} > 2$ in isolation as proof of glassy cooperativity.** Pair it directly against the **descriptive warm $\Xi_{\text{warm}}$** ($T = 0.56, t = 1.65$, same LJ pair potential and $d = 4$): if warm multi-collision LJ dynamics sits *below* $2$ (G5's $\Gamma_{\text{warm}} \approx 2.34$ suggests $\Xi_{\text{warm}} \approx 1.5\text{–}1.6 < 2$) while $\Xi_{\text{cold}}$ rises well above $2$, that directly refutes the claim that ordinary short-time pair collisions trivially exceed $\Xi = 2$.
- **Value to physicists beyond rejecting an artificial null:** Frame $\Xi$ and $V_H/V \ge \frac{1 - a/\Xi}{1 - a/M}$ as a **parameter-free, warp-invariant lower bound on effective coarse-grained move multiplicity**—not a test of pairwise microscopic forces. Unlike $\chi_4$ (which depends on arbitrary cutoff $r_c$, ensemble, and global clock fluctuations), $\Xi$ directly constrains *effective dynamical models* (such as kinetically constrained models, cage-jump descriptions, or local-motif predictors): any effective stochastic generator of the time-$t$ displacement ranks built from independent elementary updates touching $\le a$ particles (plus exact NVE single-particle velocity effects and arbitrary global warps) **must miss at least $\frac{1 - a/\Xi}{1 - a/M}$ of the regional rank variance** at that scale.

----Gemini Neon
