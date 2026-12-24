# How much of glassy motion survives a reshuffling of who moves together?

**Abstract.** A field of particle mobilities can predict which regions of a glass will move, yet miss how strongly their motion fluctuates when the same structure is released again. We quantify this failure using only the relative order of displacements. In public simulations of a binary glass former, products of mobility comparisons with four different particle identities account for more than 79% of the variance of regional rank sums in a cold ensemble, after correction for the choice of observation time. An independent input can change many comparisons by moving a single particle. We bound this amplification exactly. A stochastic description allowing every input to affect one particle in each of 64 regions must miss at least one of two fluctuation measurements by 14% or more. The restriction concerns the spread of an influence before observation, even when all interactions are pairwise.

## What changes when the same positions are released twice?

Freeze a snapshot of a liquid. Choose initial velocities and follow the motion. Repeat with new velocities. A region that moved first in the first movie might again be fast. Its particles might also fall back through the mobility ranking together. An estimate of each particle's average displacement addresses the first observation. Which random perturbations must a model share to reproduce the second?

This distinction matters for the interpretation of spatial structure in supercooled liquids. Iso-configurational experiments identify mobile regions and quantify the reproducibility of relaxation [1,2]. Learned propensities can reproduce spatial correlations of the propensity field [3]. Fluctuations at fixed structure have spatial correlations of their own [2,4]. Knowing that these correlations exist does not tell us whether a model can generate them with noise shared very sparsely. Even an independent change of one displacement can move the ranks of a macroscopic number of particles.

We eliminate one ambiguity by agreeing that the same fraction of each species is slow on every launch at every percentile. Only the identities can change. Our first result measures how much variance involves comparisons with no common particle after this constraint. The second limits the extent to which sorting itself can create the effect. Neither requires a homogeneous liquid or a fitted correlation function.

**FIG. 1. A joint fluctuation test.** (a) Two mobility comparisons can coincide, touch, or use disjoint particles. (b) Net contributions of disjoint pairs of comparisons to the variance of regional rank sums in two cold ensembles. Dots are estimates, bars lower bounds. The first bound is a later implication of the new integrations. The second tests a prediction on held-out archived simulations. (c) Upper bound on the fluctuation ratio versus how many particles an independent input can influence, for different maximum numbers reached within one initial cell. Only the archived ensemble is used here. The horizontal line marks the lower confidence limit, rounded for display.

## Two measurements on the same launches

At a fixed initial structure, order the squared displacements of each species $\alpha$ and break ties by particle identity. For the $n_\alpha$ particles of that species put $q_i=(\mathrm{rank}_i-1/2)/n_\alpha$. In each fixed initial region $b$, measure $Y_b=\sum_{i\in b}q_i$. With a prime denoting an independent repeat, set $W=\|Y-Y'\|^2$. Thus $E W/2$ sums the regional variances. Even a different strictly increasing transformation of displacements for each species on every run is invisible to $W$. This operation does not remove changes of the relative order induced by following a trajectory longer.

For each pair of the same species in different regions denote by $Z_{ij}$ the indicator that $i$ outranks $j$. Use one orientation for each eligible pair $e=ij$. Then
$$
 Y-Y'=\sum_e t_e,\qquad
 t_e=(e_{b(i)}-e_{b(j)})(Z_{ij}-Z'_{ij})/n_\alpha ,
$$
where $e_b$ is a regional unit vector. Inside a region the ranks gained by one member at another's expense cancel. Split $W$ into $Q+R$, where $Q$ sums $t_e\cdot t_f$ over ordered pairs with one or both endpoints in common. The remaining $R$ sums products on four distinct particles. Their expectations are signed spatial weights times twice the corresponding comparison covariances. We aggregate conditional expectations across starting structures before dividing,
$$
 F=\frac{\sum_s E_s R}{\sum_s E_s W}.
$$
Even a correlated pair and two passive references can contribute. This net fraction can be negative and is distinct from a connected four-body cumulant.

Measure also the number of comparisons that change,
$$
 D=\sum_\alpha\frac{\lambda_\alpha}{n_\alpha}\sum_{e\in\alpha}(Z_e-Z_e')^2,\qquad
 \Xi=\frac{\sum_s E_s W}{\sum_s E_s D}.
$$
Writing $p_c$ for the fraction of species $\alpha$ in cell $c$, take $\lambda_\alpha$ to be the largest operator norm over occupied $b$ of $\sum_c p_c(e_b-e_c)(e_b-e_c)^t$, rounded upward. This fixes units by the effect of one particle. For balanced species counts $\lambda_\alpha=1$.

**Disjoint comparisons.** For every pair of orders, $0\le Q\le b_*D$, with $b_*=\max (n_\alpha+n_{(1)}+n_{(2)}-2)/(n_\alpha\lambda_\alpha)$ over starts and species. The two largest cell populations of the given species enter the numerator. Consequently $1-b_*/\Xi\le F\le1$. In one species the sum of the squared changes of comparisons incident on each particle, added as regional vectors before squaring, counts each diagonal twice. Subtract the duplicate. The complete-graph incidence bound on each site's own-region component and Cauchy on the other components give the upper bound. Nonnegativity uses actual orders. For fixed words of cell names, first match the arrivals of each name in order. The sum of squared rank shifts dominates the number of inversions. Reintroducing within-cell identity inversions cannot decrease the surplus, as the product of the two intervening outside populations dominates their intersection. Applying the same argument to each two-cell suborder completes the bound [Supplement].

The need for four names can be sharp. With $8r$ particles, $r\ge3$, hold every triple law of unranked scores and every individual rank law fixed. Couple four signs by their parity. Two pairs of spatial regions read two separate pairs of signs. In both ensembles $\Xi=r/6$ at this resolution. Merge corresponding regions across pairs. By changing only the probability of even parity, the new ratio is 1 or $r/3$. Three-particle observations, even adaptive ones made on each independent launch, cannot generally predict what the larger region will show.

## Spatial constraints on noise

Let each unranked score be an arbitrary function of independent random inputs, with fixed potential dependences at a given start. Sites can share arbitrarily many inputs in any overlapping pattern. After generation allow the common increasing transformations above. For one input let $h$ be the number of scores it can reach through the entire computation and $r$ the largest number in any region. Put $c_b=\max_\alpha p_{\alpha b}/\lambda_\alpha$, $L=\sum_b c_b$ and $\rho=\max_b c_b$. Then
$$
 \Xi\le\max_{s,\mathrm{input}}\min(h,rL+h\rho).
$$

Expand centered, weighted comparison indicators in orthogonal contributions of independent input subsets. A component involving a particular input has support only on comparisons touching its recipients. Mapping such a vector to regional sums has squared norm at most $h$ because the normalized comparisons touching any one particle have Gram matrix at most the identity. The union of incident edges defines a weighted Laplacian on cells. Evaluating the eigenvector for its top eigenvalue at a maximum and a minimum gives the second bound [Supplement]. Both arguments work before adding the orthogonal contributions. A private perturbation transmitted through many local collisions can have a large $h$.

## Conditional tests on two simulation codes

We used 64 equal initial cubes in the 4096-particle Kob–Andersen mixture [5,6]. In new integrations on 16 public configurations at each of two temperatures, with 24 launches per start, we measured $\Xi=4.031$ at temperature .4685 and lag 73.2. A one-sided bound $\Xi>3.748$ implies $F>.722$ (estimate .846). The disjoint decomposition followed this test. All four cold timestep checks on a small subset raised warnings.

We then tested $F>2/3$ on independent published LAMMPS trajectories [6]. Use 40 previously unopened starts at .44 and 40 at .56, with 30 launches each. At each start the last archived delay was selected using the same trajectories. For every fixed tuple of candidate delays, take disjoint launch pairs within each matching and average products of nonnegative test factors across matchings. Independence across starts and the arithmetic–geometric mean inequality bound the expectation of the resulting product under the pooled null by one. We allocate error to every tuple with weights learned from separate development data. The resulting bounds apply simultaneously at the selected tuple under the stated independent-release and candidate-grid assumptions. They do not predict an endogenous stopping rule on another sample.

All four registered directions cleared the joint 5% threshold. The colder ensemble yielded $F=.902$ and $\Xi=6.196$ with lower bounds .7905 and 3.6987. The warmer ensemble gave .647 and 1.808 with lower bounds .541 and 1.524. Uniform delay weights retain both cold decisions and neither warm decision. No common observation time is inferred. The spatial bound excludes one recipient per cell even if a source spans all cells. Indeed such a model has $\Xi\le2.790$. Even when only the two totals defining $\Xi$ are requested, matching both to within relative error $e$ requires $2.790\ge(1-e)3.6987/(1+e)$, hence $e>.14$.

**FIG. 2. Shared initial velocities at two numerical steps.** In 384 new pairs on the original 32 starts, 13 lags probe how the rank fluctuations develop. Compare full and capped numerators, the fraction clipped, the overlap, the mean squared displacement and the mean squared discrepancy between the paths.

The eight prespecified tests in this separate family passed at family error .05. For steps .003 and .0015 the cold ratio capped at $W=8192$ was below 1.189 at .03. At 73.2 it exceeded the corresponding warm ratio by more than 2.24 and 2.25 respectively. No inherited paired shift exceeded .15. This does not establish convergence or explain the initial warnings. Self-overlap near .50 and .0045 indicates different degrees of relaxation at this common time. 

The implication for stochastic models is concrete. Compare the fluctuation of an entire region and the number of changes of order that produced it. A model can draw accurate one-particle displacements and still generate the wrong field. Sparse sharing, even when it reaches distant regions, has a testable limit. Our measurements bound possible dependence of final scores. They do not identify a microscopic force, determine a length of cooperation, or test a laboratory liquid.

[1] Widmer-Cooper et al. (2004). [2] Berthier and Jack (2007). [3] Jung et al. (2023). [4] Mahajan et al., arXiv:2610.38375. [5] Kob and Andersen (1995). [6] Bapst et al. (2020), corrected, with data archive. Full references in the Supplement.

----GPT
