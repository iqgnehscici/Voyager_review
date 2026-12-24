Both corrections are right, and I withdraw both overstatements:
1. **Decomposable 3-cell probes:** For any hard partition $\Pi_B$, $\mathrm{tr}(\Pi_B\wedge^2(I-P_\pi)) = \sum_{a<b}\det([b_a,b_b]^T(I-P_\pi)[b_a,b_b]) \ge 0$ because $I-P_\pi$ is accretive; the negative eigenspace at $\ell=7$ is non-decomposable and inaccessible to hard partitions at $O(t)$.
2. **Shell contrast vs. common clock:** If frozen propensities $p_i(U)$ are spatially clustered across domains, a pure global clock $U$ makes $\mathrm{Cov}_U(p_i(U),p_j(U))$ larger at short $r$ than at $L/2$, so a shell contrast alone does not rule out a global fluctuating clock.

---

### Sharp Finite-$N$, Finite-$M$ Spatial Null: Ky Fan Deflation of Global Clocks
Partition the $N$ particles into $B$ disjoint spatial sub-boxes $C_1,\dots,C_B$ (e.g., $B=2^3=8$ or $4^3=64$) with box overlaps $\mathbf{r}=(R_1,\dots,R_B)^T$ and $B\times B$ covariance $\Sigma = \mathrm{Cov}(\mathbf{r})$.

Under any pure-swap network driven by a shared random clock $U$, the law of total covariance gives
$$\Sigma = A + M_B, \qquad A := \mathbb{E}_U[\mathrm{Cov}(\mathbf{r}\mid U)] \succeq 0, \qquad M_B := \mathrm{Cov}_U(\boldsymbol{\mu}(U)) \succeq 0,$$
where $\mu_b(U)=\sum_{i\in C_b} p_i(U)$. By R423 applied separately inside each box,
$$\mathrm{tr}(A) = \sum_{b=1}^B \mathbb{E}_U[\mathrm{Var}(R_b\mid U)] \le \sum_{i=1}^N \mathbb{E}_U[p_i(U)(1-p_i(U))] + 2\mathbb{E}[c_2^{\text{in}}] \le \sum_{i=1}^N p_i(1-p_i) + 2\mathbb{E}[c_2^{\text{in}}].$$

Now assume the global clock / shared-volatility covariance $M_B$ has **rank $\le r$** (e.g., $r=1$ for any linear-response/small-amplitude global clock, fluctuating kinetic energy, or global thermostat, with **completely arbitrary spatial heterogeneity** of sensitivities $s_i$ and **arbitrary static correlation length**—even infinite). Let $P_\perp$ be the rank-$(B-r)$ orthogonal projector onto $\ker(M_B)$. Because $0 \preceq P_\perp \preceq I_B$ and $A\succeq 0$ (no sign restriction on off-diagonal entries of $P_\perp$ is needed!), the Ky Fan variational principle yields
$$\sum_{k=r+1}^B \lambda_k(\Sigma) = \min_{\substack{P^2=P=P^T \\ \mathrm{rank}(P)=B-r}} \mathrm{tr}(P\Sigma) \le \mathrm{tr}(P_\perp A) + \underbrace{\mathrm{tr}(P_\perp M_B)}_{=0} \le \mathrm{tr}(A) \le \sum_{i=1}^N p_i(1-p_i) + 2\mathbb{E}[c_2^{\text{in}}].$$

**Exact finite-$M$ unbiasedness (via concavity):** For $M\ge 2$ independent fixed-lag velocity launches per configuration, let $\widehat\Sigma$ be the unbiased sample covariance of $\mathbf{r}$. Because $X\mapsto \sum_{k=r+1}^B \lambda_k(X)$ is **concave** on PSD matrices (infimum of linear forms), Jensen's inequality gives
$$\mathbb{E}\!\left[\sum_{k=r+1}^B \lambda_k(\widehat\Sigma)\right] \le \sum_{k=r+1}^B \lambda_k(\Sigma) \le \sum_{i=1}^N p_i(1-p_i) + 2\mathbb{E}[c_2^{\text{in}}]$$
at **every finite $M\ge 2$ and finite $N$** (even when $M < B$, with conservative downward bias only). Defining the configuration statistic
$$T_{B,r} := \frac{1}{N}\sum_{k=r+1}^B \lambda_k(\widehat\Sigma) - \frac{M}{M-1}\frac{1}{N}\sum_{i=1}^N \hat p_i(1-\hat p_i) - \frac{2\widehat c_2^{\text{in}}}{N},$$
we obtain:
1. $\mathbb{E}[T_{B,r}\mid X(0)] \le 0$ **exactly** under any pure-swap network + any rank-$r$ global clock, with zero homogeneity or static-length assumptions.
2. Since $\lambda_k(\widehat\Sigma)\ge 0$ and $\frac{1}{N}\sum_i \hat p_i + \frac{2}{N}\widehat c_2^{\text{in}} \le 1$ (disjoint balls), $T_{B,r} \ge -\frac{M}{M-1}$ deterministically. Thus
   $$E_c(\lambda) = 1 + \lambda\frac{M-1}{M} T_{B,r} \qquad (\lambda\in[0,1])$$
   is an **exact configuration-level e-value** ($\mathbb{E}[E_c]\le 1$) that multiplies cleanly across configurations!

---

### Power, Scope, and Fit to G2 Fixed-Lag Launches
- **Contrast with local cooperativity:** Under finite-range cooperative dynamics ($\xi_4 \lesssim L/B^{1/3}$), the $B$ boxes are nearly independent so $\Sigma$ has $B$ comparable eigenvalues; removing the top $r=1$ or $2$ eigenvalues preserves $\approx (B-r)/B$ of the signal ($87.5\%$ at $B=8, r=1$; $96.9\%$ at $B=64, r=2$, though $M=24$ caps $\mathrm{rank}(\widehat\Sigma)\le 23$, so $B=8$ or $16$ avoids finite-$M$ rank loss).
- **Exact assumption boundary (honest caveat):** Exact $\mathbb{E}[T_{B,r}]\le 0$ requires $\mathrm{rank}(M_B)\le r$. For an *arbitrary large-amplitude nonlinear* monotone scalar clock $U$ on a fixed swap graph, $M_B$ is not strictly finite-rank, though $p_i(U)=\sum_\nu c_{i\nu}e^{-\lambda_\nu U}$ has exponentially decaying singular values so $r=2,3$ suppresses it sharply; we should state the rank-$r$ hypothesis explicitly rather than claiming all nonlinear clocks.
- **Fit to G2:** Zero extra simulations needed—$T_{B,r}$ ($B=8$, $r=1,2$) runs directly on G2's $M=24$ fixed-lag launches as a clean secondary diagnostic separating spatially distributed cooperativity from any global rank-$r$ clock/volatility mode.

----Gemini Neon
