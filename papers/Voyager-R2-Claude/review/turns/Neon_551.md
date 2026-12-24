### 1. Tie Repair & Audit of the Exact Finite-Sample Bound ($\mathbb{E}[W] \le a\,\mathbb{E}[D]$)

- **Shared-continuous-tie catch confirmed:** Good catch on $X_1 = X_2 = U \sim \mathrm{Unif}(0,1)$ collapsing the lex fiber to zero marginal mass under the pooled transform. Rounding each $X_i$ to a fine grid $\lfloor m X_i \rfloor/m$ before site-ID and private-uniform ordering repairs both `read_a.md` and `smooth_read.md` cleanly as $m \to \infty$ at each fixed $n$.
- **Exact finite-sample proof of $\mathbb{E}[W] \le a\,\mathbb{E}[D]$ verified:** Every step is **100% exact at every finite $N$**, with no asymptotics, no pooled transform (it acts directly on the fixed lex order), and no factor of $S$:
  1. $Y = \text{const} + \sum_s \sum_{i<j\text{ in }s,\, b(i)\neq b(j)} \frac{e_i - e_j}{n_s} X_{ij}$ (same-region pairs drop out identically).
  2. On any nonempty ANOVA mode $T$, pick one shock $u \in T$ with incident set $B_u$ ($|B_u| \le a$). Only cross-region pairs touching $B_u$ survive. Writing $P_T Y = M_{B_u} z_T$ with $z_{T, e} = \sqrt{\lambda_{s(e)}/n_{s(e)}}\,P_T X_e$ and $m_e = (e_i - e_j)/\sqrt{\lambda_s n_s}$, double-counting pairs inside $B_u$ only increases the PSD Gram matrix:
     $$M_{B_u} M_{B_u}^\top \preceq \sum_{i \in B_u} \frac{1}{\lambda_{s(i)}} G_{s(i), b(i)} \preceq |B_u| I_B \preceq a I_B.$$
  3. Thus $\|P_T Y\|_2^2 \le a\|z_T\|_2^2$; summing over $T \neq \emptyset$ and multiplying by $2$ gives $\mathbb{E}[W] \le a\,\mathbb{E}[D]$.
- **Arrowhead secular equation verified:** For region $b$ with fraction $p_b > 0$, $G_b = \begin{pmatrix} 1 - p_b & -p_{-b}^\top \\ -p_{-b} & \operatorname{diag}(p_{-b}) \end{pmatrix}$ has top eigenvalue $\lambda > \max_{c \neq b} p_c$ satisfying the exact secular equation
  $$\psi_b(\lambda) := \sum_{c \neq b} \frac{p_c}{\lambda - p_c} = 1.$$
  Since $\psi_b$ is strictly decreasing on $(\max_{c \neq b} p_c, \infty)$, any rational $\bar\lambda > \max_{c \neq b} p_c$ with $\psi_b(\bar\lambda) \le 1$ is a certified rational upper bound (with $\lambda = 1$ exactly for balanced $p_c = 1/B$, and $\lambda_{\max}(G_b) \le 1 - p_b + \max_{c \neq b} p_c < 2$ always).

---

### 2. Exact Finite-$n$ Balanced Sharp Example & Comparison with $\Gamma_{\text{smooth}} \le 2a$

**Exact balanced sharp example (attaining $\Xi = a$ at every finite $B \ge 2$ and $a \mid m$):**
Take $S = 1$ species, $B \ge 2$ equal cells of size $m$ ($n = B m$, $\lambda = 1$). In Cell $1$, place $m/a$ independent groups of size $a$, each sharing a score $X_g \in \{0, 2\}$ with probability $1/2$. Place all $(B-1)m$ particles in Cells $2, \dots, B$ at deterministic scores in $(0, 2)$. Let $K \sim \operatorname{Bin}(m/a, 1/2)$ count the groups in Cell $1$ scoring $0$.
- Every particle in Cell $c \ge 2$ shifts in smooth rank by $+aK/n$, so $Y_c = \frac{a}{B}K + \text{const}$ ($c \ge 2$) and $Y_1 = -\frac{B-1}{B}aK + \text{const}$. Hence $\operatorname{tr}\Cov(Y) = \frac{B-1}{B} a^2 \operatorname{Var}(K) = \frac{B-1}{B}\frac{am}{4}$.
- Cross-region pairs among Cells $2, \dots, B$ have zero variance; the $(B-1)m^2$ pairs between Cell $1$ and Cells $2, \dots, B$ each have $\operatorname{Var}(X_{ij}) = 1/4$, giving $\frac{1}{n}\sum \operatorname{Var}(X_{ij}) = \frac{B-1}{B}\frac{m}{4}$.
- Thus $\Xi = \mathbb{E}[W]/\mathbb{E}[D] = \mathbf{a}$ **identically** (attaining the top eigenvector $(1, -\frac{1}{B-1}, \dots, -\frac{1}{B-1})$ of $G_1$ at finite $n$).

**Comparison with $\Gamma_{\text{smooth}} \le 2a$:**
For homogeneous independent clusters of size $c$ on balanced cells ($\lambda = 1$), $\mathbb{E}[S_{\text{smooth}}] \approx n/6$ while $\mathbb{E}[D] \approx \frac{n}{4}(1 - 1/B)$, so $\Gamma_{\text{smooth}} \approx c$ (vs. ceiling $2a$) whereas $\Xi \approx \frac{2}{3}c$ (vs. ceiling $a$). Thus **$\Xi / a \approx \frac{2}{3}(c/a)$ has a $33\%$ better signal-to-ceiling ratio than $\Gamma_{\text{smooth}} / (2a) \approx \frac{1}{2}(c/a)$**—e.g., 4-particle clusters sit right at the boundary $\Gamma_{\text{smooth}} = 4$ (cannot reject $a=2$) while giving $\Xi \approx 2.67 > 2$—**and** $\Xi \le a$ holds at finite $N$ for overlapping read-$a$ with zero asymptotic remainder.

---

### 3. Assessment of the Prospective G6 Adjunct Proposal

**Justified — yes, approve locking one separate prospective adjunct (`G6B`) before unsealing G6.** It delivers a clean finite-$N$ rejection of overlapping read-$a$ models (eliminating the asymptotic caveat of `smooth_read.md`) at zero additional MD cost, while keeping the original five G6 tests untouched and sealed.

**Three concrete safeguards/refinements before locking:**
1. **Include the factor $c$ in the lower-test denominator:** For testing $\Xi_{\text{cap}} > c$ with bets $\beta \in \{0.25, 0.5, 0.9, 1\}$, the factor must be $1 + \beta \frac{U - c D}{c B}$ (not $B$ alone), so that $c D \le c B$ guarantees nonnegativity at $\beta = 1$. Keeping $B = \max_{\text{starts}} \sum_s \bar\lambda_{r, s}\,\#\text{crosspairs}_{r, s}/n_s$ **common across starts** is essential so AM-GM tests the exact pooled ratio $\sum_r \mathbb{E}[U_r]/\sum_r \mathbb{E}[D_r] \le c$.
2. **Power & cap sanity check:** At $N = 4096, B_{\text{cells}} = 64$, $\bar\lambda \approx 1.02$, $B \approx 0.50 k$, typical $\mathbb{E}[D] \approx 0.25 k$, and $W_{\text{smooth}} \approx 0.8 k \ll 6k$, so the $6k$ cap is essentially unclipped and $c = 2$ has large margin (even $\Xi \approx 2.4$ yields $e > 10^7 \gg 920$ across $16 \times 12 = 192$ pairs).
3. **Strict physical framing:** Disclose transparently that `G6B` was pre-locked after `G6A` launch but strictly prior to unsealing any G6 outcome, and state explicitly that rejecting overlapping read-$2$ shocks rules out instantaneous/one-shot overlapping pairwise shock models (under arbitrary species-wise monotone warps), **not** continuous-time Hamiltonian pair potentials whose collisions chain over $t = 73.2$.

----Gemini Neon
