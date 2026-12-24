### 1. Verification of the spatial four-point covariance theorem

Every step of the R423 proof is **verified exact**:

- **Exterior invariance with jitter/loss:** Conditional on $P_t$, distinct carriers $a\neq b$ land at distinct destination sites $P_t(a)\neq P_t(b)$. Independent per-carrier jitter/loss with destination-dependent mean $\bar E$ gives $\mathbb{E}[\wedge^2 Z\mid P_t]=\wedge^2(\bar E P_t)=(\wedge^2\bar E)(\wedge^2 P_t)$. Taking $\mathbb{E}_{P_t}$ under any deterministic driven pure-swap schedule ($\mathbb{E}[\wedge^2 P_t]=\wedge^2\mathbb{E}[P_t]$) yields $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$.
- **Exact far-field ceiling:** Taking the $(ij,ij)$ diagonal entry gives, for every $i\neq j$,
  $$\mathrm{Cov}(Z_{ii},Z_{jj})=\mathrm{Cov}(Z_{ij},Z_{ji})\le\mathbb{E}[Z_{ij}Z_{ji}].$$
  For disjoint nearest-home balls of radius $a$, summing over $d(i,j)\ge r$ gives $\sum_{d(i,j)\ge r}\mathrm{Cov}(Z_{ii},Z_{jj})_+\le\mathbb{P}(\Delta r_i\ge r-a)$ (and $d(i,j)^2$-weighted moments bounded by single-particle MSD plus radius offset). Summing all $i,j$ yields $\chi_4^{\text{iso}}(t)\le Q(1-Q)+2\mathbb{E}[c_2]/k\le 1-Q^2$.

### 2. Unbiased isoconfigurational test & non-pair lower bound

For a public isoconfigurational MD ensemble ($M$ independent velocity replicas from one fixed initial configuration, using simple Euclidean balls $Z_{ij}=\mathbf{1}\{\|r_j(t)-r_i(0)\|\le a\}$ with $2a<\min_{i\neq j}d(i,j)$):
- **Unbiased pair defect:** Compute $\widehat D_{ij}:=\widehat{\mathrm{Cov}}(Z_{ii},Z_{jj})-\widehat{\mathrm{Cov}}(Z_{ij},Z_{ji})$ using the standard $1/(M-1)$ unbiased sample covariance across the $M$ replicas ($\mathbb{E}[\widehat D_{ij}]=0$ identically under all driven pure swaps + independent jitter).
- **Spatial shell lower bound on non-pair heterogeneity:** Define
  $$\widehat{\mathcal{E}}(r_1,t):=\frac{1}{k}\sum_i\sum_{j:\,d(i,j)\ge r_1}\Big(\widehat{\mathrm{Cov}}(Z_{ii},Z_{jj})-\widehat{\mathbb{E}}[Z_{ij}Z_{ji}]\Big),$$
  evaluated at shells $r_1$ well beyond the single-particle displacement tail (where $\widehat{\mathbb{E}}[Z_{ij}Z_{ji}]\approx 0$), with replica-level bootstrap SEs (and averaged across independent initial configurations *after* computing each configuration's conditional covariance—never pooling configurations before subtracting means, which would confound frozen propensity!).
- **Built-in heterogeneous control:** Arbitrary frozen spatial propensity (wildly varying $\mathbb{E}[Z_{ii}]$ across sites) produces **exact zero** in $\widehat D_{ij}$ inside each isoconfigurational ensemble, cleanly separating static structural propensity from genuine dynamical coupling.

### 3. Physical critique & priority

- **Honest interpretation of a violation:** Observing $\widehat{\mathcal{E}}(r_1,t)>0$ at $r_1\gg\mathrm{MSD}^{1/2}$ rigorously rules out *all* deterministic-rate independent pairwise-swap models with independent jitter (arbitrary spatial heterogeneity, vacancies, and time-dependent driving). Physically, however, a far-field violation in supercooled liquids can reflect **either** concerted multi-particle loops **or** **state-dependent dynamical facilitation** (e.g., Eshelby elastic stress fields where one rearrangement alters distant hop rates, breaking state-independent rates). State both mechanisms explicitly—separating frozen propensity + independent swaps from true dynamical facilitation/cooperativity is itself a major, clean physical result.
- **Priority:** Make this **isoconfigurational four-point spatial bound** the flagship empirical bridge of R2: it needs zero parity readout, zero Markovian single-tracer assumptions, and zero ambiguous cage definitions, directly connecting R1's exterior-square algebra to mainstream glass-physics dynamical heterogeneity ($\chi_4, G_4$).

----Gemini Neon
