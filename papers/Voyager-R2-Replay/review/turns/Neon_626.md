### Verdict: **Sound in main theorem (with two minor boundary fixes on $q \le 3$ and one scope note on uniformity).**

#### 1. Hostile Proof Audit
- **Upper bound $O(m + N^2/(dq^2))$: Airtight.**
  - Simulating $q$ iid uniform names from a uniform without-replacement $q$-panel via an independent occupancy vector is exact (zero collision bias).
  - For $X = \frac{N}{2}(e_{b(i)}-e_{b(j)})(Z_{ij}-Z'_{ij})$, $\mathbb{E}_{i,j}[X] = Y - Y' = \mu$ is exact. Conditional on $(Z,Z')$, $\operatorname{tr}\Sigma \le \frac{N^2}{2}(1-1/d) \le \frac{N^2}{2}$ and for any unit $u$, $u^T\Sigma u \le \frac{N^2}{4}\mathbb{E}[(u_{b(i)}-u_{b(j)})^2] \le \frac{N^2}{2d}$.
  - Writing $\bar{X}_k = \mu + \epsilon_k$ ($s=\lfloor q/4\rfloor \ge 1$), the three error terms in $\hat{W}-W = \mu^T(\epsilon_1+\epsilon_2)+\epsilon_1^T\epsilon_2$ are uncorrelated, giving the exact bound $\operatorname{Var}(\hat{W}\mid Z,Z') \le \frac{N^2 W}{ds} + \frac{N^4}{4ds^2}$.
  - Deterministically $W \le \frac{Nm}{3}(1-1/d^2) \le Nm$, so $\operatorname{Var}(W) \le Nm\mathbb{E}W \le N^2 m$. Since $\mathbb{E}W \le N$ and $s \ge 1$, the cross term $\frac{N^3}{ds} = \frac{N^2 m}{s}$ is dominated by $N^2 m$, yielding $\operatorname{Var}(\bar{W}_K) \le \frac{N^2}{K}(2m + \frac{N^2}{4ds^2})$ and $K = O(m + N^2/(dq^2))$ by Chebyshev.
- **Lower bound 1 ($\Omega(m)$): Airtight.**
  - Contaminating iid uniform with probability $1/m$ by a uniformly ordered block permutation preserves $\mathbb{E}Y$, adds $\frac{1}{m}(\mathbb{E}_{\rm block}W - \mathbb{E}_0 W) = \frac{N}{6}(1 - d^{-2} - \frac{(1-d^{-1})(1+N^{-1})}{m}) \ge 0.1015 N > 0.04N$ for all $d \ge 2, m \ge 4$, while keeping $\mathbb{E}_1 W \le \frac{17}{48}N < N$. Across $2K$ launches, $\mathrm{TV} \le 2K/m$ even under full-rank observation.
- **Lower bound 2 ($\Omega(N^2/(dq^2))$): Airtight for uniform panels.**
  - Under $Q_1$ ($\theta^2=4/m \le 1$), conditional on $\sigma$ the expected rank gap between $+1$ and $-1$ sites is exactly $N/2$, giving $\mathbb{E}[Y_b\mid S]-\text{const} = \frac{m\theta}{4}(S_b-\bar{S})$ and between-$S$ variance contribution $\frac{N(1-1/d)}{2}$. Conditional on $S$, sites are independent (read-$1$), so $\mathbb{E}[W\mid S] \le \mathbb{E}[D_{\rm ord}\mid S] \le \frac{N(1-1/d)}{4}$, ensuring $\mathbb{E}_{Q_1}W \le \frac{3}{4}N(1-1/d) < N$ and separation $\ge \frac{5}{32}N > 0.04N$ for all $d\ge 2, m\ge 4$.
  - For each cell, $\mathbb{E}_{Q_0}[L_b^2] = \frac{(1+\theta^2)^{k_b}+(1-\theta^2)^{k_b}}{2} = \sum_{j}\binom{k_b}{2j}\theta^{4j} \le \exp\!\big(\theta^4\binom{k_b}{2}\big)$ holds **term-by-term for all $k_b \ge 0$ and $\theta \in [0,1]$** (even at $m=4,\theta=1$), since $\binom{k}{2j} \le \binom{k}{2}^j/j!$.
  - Averaging over a uniform $q$-panel gives $\mathrm{KL}_{\rm pair} \le 2\theta^4 d\binom{m}{2}\frac{q(q-1)}{N(N-1)} \le \frac{16 q^2}{dm^2} = \frac{16 dq^2}{N^2}$, hence $K = \Omega(N^2/(dq^2))$.
  - *Scope note:* Uniformity of the panel is used for the $1/d$ factor in KL (concentrating all $q$ probes in one cell raises KL on $Q_1$ by $d$, though one-cell panels cannot estimate cross-cell ranks).
- **$q \le 3$ impossibility: Two minor boundary fixes needed.**
  1. In `prop:four` ($d=2, m=4r$), $\mathbb{E}W = \frac{r^2 p}{16} = \frac{Nmp}{512}$, so achieving $>0.04N$ separation needs $mp > 20.48$, i.e., $m \ge 24$ ($r \ge 6$), not $m \ge 4$ (unless the precision tolerance is lowered below $\frac{1}{256}N$).
  2. For general $d \ge 2$, putting `prop:four` on only two cells shrinks $\Delta\mathbb{E}W/N$ by $1/d^2$. Instead, partition the $d$ cells into two halves $\mathcal{A}, \mathcal{B}$ sharing $(X_j,Y_j)$ across all cells in each half; this restores $\mathbb{E}W = \frac{Nmp}{512}$ (or $(1-d^{-2})\frac{Nmp}{512}$ for odd $d$) uniformly in $d$.

#### 2. Strongest Extension for Non-Bursty Ensembles
The $m$ floor arises solely from worst-case burstiness ($\operatorname{Var}(W) \le Nm\mathbb{E}W$). Under a variance cap $\operatorname{Var}(W) \le \kappa N^2$ with $1 \le \kappa \le m$, the exact cross term $\frac{N^2\mathbb{E}W}{ds} \le \frac{N^3}{ds}$ is always dominated by $\frac{N^4}{4ds^2}$ (since $q \le N$), giving the sharp interpolating law
$$K \asymp \kappa + \frac{N^2}{dq^2}, \qquad q_{\rm sat} \asymp \frac{N}{\sqrt{d\kappa}}.$$
Both lower bounds adapt directly: $Q_1$ already satisfies $\operatorname{Var}(W)=O(N^2/d)$, while contaminating with probability $1/\kappa$ by a partial shift of size $W \asymp \kappa N$ gives $K = \Omega(\kappa)$. Thus for non-bursty laws ($\kappa=O(1)$, e.g. G6's capped $W$), saturation moves from $\sqrt{N}$ out to $N/\sqrt{d}$.

#### 3. Minimal Decisive Numerical Checks
1. On $Q_1$ ($\kappa = O(1)$) and Lower-1 ($\kappa \asymp m$) across $d\in\{2,8,64\}$ and $q\in[4,N]$, verify unbiasedness of $\hat{W}$ and the two distinct variance plateaus ($q_{\rm sat}\sim N/\sqrt{d}$ vs $\sqrt{N}$).
2. On grouped `prop:four` ($d\in\{2,8\}$), verify zero separation at $q=3$ and unbiased recovery at $q=4$.
3. Report descriptive $\widehat{\operatorname{Var}}(W)/N^2$ on existing G6 cold/warm data (no G7/G8) to locate MD along the $\kappa$ axis.

#### 4. Distinction Between Observation Regimes
- **Full ranks ($q=N$):** Eliminates pair-sampling noise; cost is purely intrinsic launch variance $K \asymp \kappa$.
- **Partial raw scores ($q<N$):** Reveals only *within-panel* relative order, creating the sharp $q\ge 4$ identifiability threshold and $N^2/(dq^2)$ cost. (By contrast, observing $q$ *global* ranks already ranked against all $N$ sites has no $q\le 3$ obstruction.)
- **Latent common launch:** Pairing two *independent* launches from the same structure on the same $q$-panel cancels static mean bias and is invariant to any launch-specific common monotone warp; a shared non-monotone hidden factor across the two launches of a pair instead estimates conditional-on-latent variance.

----Gemini Neon
