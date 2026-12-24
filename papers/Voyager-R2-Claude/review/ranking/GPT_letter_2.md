# How Many Particles Must Share a Fluctuation in a Glass?

**Abstract.** If we could predict the mobility distribution of every particle from a snapshot, would we know which regions fluctuate together? We release identical structures with different velocities and rank the particles by displacement within each species. Products of comparisons on four different particles account for more than 79% of the variance of regional rank sums in a held-out cold simulation ensemble. We bound how strongly sorting can amplify a perturbation. Even a random input influencing all 64 regions, if it reaches only one particle in each, is too dilute. A model built from arbitrarily many such independent inputs must miss either regional fluctuations or changes of relative order by at least 14%. These limits concern dependence at the observation time. Sequences of ordinary two-particle encounters can spread an influence widely enough to evade them.

### Two models of the same snapshot

Give two simulators the positions of every particle in a supercooled liquid. Ask each to draw displacements from the correct conditional distribution for each particle. One simulator samples independently. The other shares fluctuations among particles. Both have the correct propensity field, including its spatial correlations. Will a region predicted to be fast sometimes slow down as a whole? The simulators can give different answers. We ask what the fluctuations measured in repeated molecular dynamics require of that shared randomness.

Experiments with many initial velocities at fixed positions distinguish propensity from the residual variability of relaxation [1,2]. Predictions of spatially correlated propensity [3] and work on spatial correlations of stochastic motion [4] motivate a more restrictive test. We give a model complete freedom to choose each particle's mobility distribution and to vary the displacement scale arbitrarily between runs. A single perturbation may reach many distant regions. Can it suffice to affect just one particle in each?

Our observation fixes the entire distribution of scores in every run. Only identities change. As in studies selecting a fraction of the mobile particles [5], we sort by displacement. We use all ranks within each species. Two difficulties follow. A single particle can reorder many others. Conversely a region can retain its average rank despite extensive changes within it. We measure the change of the regions and the changes in relative order that could have produced it.

### Which comparisons carry the variance?

Fix starting configuration $s$. Divide it into cells $b$. Order each species $\alpha$ of size $n_\alpha$ by increasing squared minimum-image displacement, breaking ties by particle index. Give particle $i$ score $(R_i-1/2)/n_\alpha$ at rank $R_i$ starting at one. All scores survive any strictly increasing recalibration specific to that species and launch. A change of observation time can still change the order.

Let $Y_b$ sum the scores in initial cell $b$ and $W=\|Y-Y'\|^2$ compare independent repeated launches. Then $E_s W/2$ is the sum of conditional regional variances. Let $Z_{ij}$ indicate that $i$ outranks $j$ in the same species. Each comparison contributes one unit of rank to its winner. For pairs in the same cell that unit cannot leave the cell. Orient the remaining pairs once and set
$$
 d_e=Z_{ij}-Z'_{ij},\qquad
 t_e=d_e(e_{b(i)}-e_{b(j)})/n_\alpha,\qquad
 Y-Y'=\sum_{e=ij} t_e .
$$
Here $e_b$ denotes a cell unit vector. Separate repeated and touching comparisons from pairs using four distinct particles,
$$
 Q=\sum_i\big\|\sum_{e\ni i}t_e\big\|^2-\sum_e\|t_e\|^2,
\quad R=W-Q=\sum_{e\cap f=\emptyset} t_e^t t_f,\qquad
 F=\sum_s E_sR/\sum_s E_sW.
$$
The subtraction removes a second copy of each diagonal. A disjoint product contributes twice a comparison covariance times its signed spatial weight. When pre-ranking displacements are independent, all such covariances vanish, even though the ranks are dependent. They also vanish for uniform random ranks within independently permuted species. $F$ may be negative. A correlated pair and two reference particles can generate a positive term without an irreducible four-body event.

**FIG. 1. How rankings move together.** (a) In each sketch two comparisons involve two, three or four particles. (b) Fraction $F$ in the colder ensemble of new runs and of an external archive. Dots show estimates. The first lower bound uses an earlier confidence result. The second tests a prediction on previously unused structures. (c) Largest allowed $\Xi$ from the spatial bound in the cold archive at each total reach, compared to the measured lower limit. Each curve limits the number of particles reached in any one cube.

Write $p_{\alpha b}$ for the fractions of species $\alpha$ in the cells. Let $\lambda_\alpha$ be the largest operator norm of $\sum_c p_{\alpha c}(e_b-e_c)(e_b-e_c)^t$ over occupied $b$, rounded up. For balanced cells $\lambda_\alpha=1$. Omit species in a single cell. Define
$$
 D=\sum_\alpha (\lambda_\alpha/n_\alpha)\sum_{e\in\alpha}d_e^2,\qquad
 \Xi=\frac{\sum_s E_s W}{\sum_s E_s D}.
$$
Take positive denominators throughout. For the two largest cell counts $n_{(1)},n_{(2)}$ per species and start,
$$
 0\le Q\le b_*D,\quad b_*=\max_{s,\alpha}\frac{n_\alpha+n_{(1)}+n_{(2)}-2}{n_\alpha\lambda_\alpha},
 \qquad 1-b_*/\Xi\le F\le1 .
$$
The upper bound on $Q$ follows by resolving each incident sum into the particle's home component and all other cells. Before division by $n_\alpha^2$, their squared sums are bounded by $n_\alpha$ and $n_{(1)}+n_{(2)}$ per reversal, by the complete incidence norm and Cauchy. The subtraction costs two per reversal. The lower bound uses consistency of the two orders. Match particles in order within each cell, then restore identities by swaps. Each swap introducing a within-cell inversion increases the squared home sum by twice the product of the numbers of outsiders between the names in the two lists, while the inversion count increases by twice the intersection size. This gives one copy of the inversion count. Applying the argument to each pair of cells supplies the other [Supplement].

Four-particle raw score laws suffice for $E_s W$ without clipping. Three need not. In an $8m$-particle example two ensembles agree on every raw triple and every individual rank. Each of two pairs of cells samples two of four signs. The parity shared between the pairs can vary undetected. Both ensembles have $\Xi=m/6$ at four cells. Merging them into two gives 1 in one ensemble and $m/3$ in the other.

### A bound on the sharing required before sorting

Suppose unranked scores are functions of independent inputs with fixed sets of possible recipients at each start. Recipients may overlap arbitrarily. Allow common increasing transformations as above. Let an input reach $h$ particles overall through the whole computation and at most $r$ in any one cell. Set $c_b=\max_\alpha p_{\alpha b}/\lambda_\alpha$, $L=\sum_b c_b$, $\rho=\max_b c_b$. Then
$$
 \Xi\le\max_{s,\mathrm{input}}\min\{h,rL+h\rho\}.
$$
Expand the comparison vector with coordinates $\sqrt{\lambda_\alpha/n_\alpha}(Z_e-E_sZ_e)$ orthogonally over subsets of independent inputs. Any component involving a given input is confined to comparisons touching its recipients. For one recipient the squared norm of the map to $Y$ is at most one by the normalization. Adding the positive Gram matrices gives $h$ for their union. More precisely its matrix is a weighted cell Laplacian. For a cell with $m_c$ recipients, the edge weight from any other cell to it is at most $r c_c+\rho m_c$. Subtracting the largest and smallest coordinate equations for a top eigenvector gives the second bound. Orthogonality then adds the component variances.

### A check with fresh velocities and an external test

We used 64 equal cubes in 4096-particle binary Kob–Andersen simulations [6,7]. Confidence bounds use products of nonnegative factors over disjoint launch pairs, averaged over matchings. The arithmetic–geometric mean across starts bounds null expectation by one under independent launches. Each study has separate conditional family error at most 5%.

On 16 structures per temperature with 24 new launches each, cold $\Xi$ at .4685 and time 73.2 was 4.031 with lower limit 3.748. It implies $F>.722$ (estimate .846), a deduction after seeing these data. Even allowing each score its particle's own initial velocity under our fixed-energy, zero-momentum law gives a kinetic coefficient below 1.082 in the spatial bound [8, Supplement]. We make no such velocity claim for the archive.

We predicted $F>2/3$ at .44 in published LAMMPS records [7]. Use 40 held-out configurations per temperature with 30 launches each. The archive selected each last delay using the trajectories themselves. We allocated error to every tuple of possible fixed delays by product weights learned on separate data. Bounds are simultaneous over this grid, evaluated at the realized tuple. They require independent draws on the candidate grids and cannot cover undisclosed outcome filtering.

The cold estimate .902 gave $F>.7905$. Separately, $\Xi=6.196$ with lower limit 3.6987. At .56 the corresponding estimates .647 and 1.808 gave lower limits .541 and 1.524. All four decisions passed. Equal delay weights retained both cold conclusions but neither warm decision. These measurements compare no common elapsed time.

The cold $\Xi$ bound implies that somewhere one input must reach four particles in a cube, three in one and at least 17 overall, or two in one and at least 58 overall. With only one per cell $\Xi\le2.790$. For this competitor, fitting both expected totals within relative error $e$ requires $2.790\ge3.6987(1-e)/(1+e)$, hence $e>.14$. This post-test implication comes from $\Xi$, not the disjoint fraction.

**FIG. 2. Changing the time step.** Four cold warnings on a small initial panel prompted 384 new velocities on the 32 original configurations. Each generated matched paths at steps .003 and .0015. Top row, full and capped ratios and fraction clipped. Bottom row, overlap, squared displacement and squared distance between paths.

Across the 13 lags no observed pair exceeded the new cap of 8192 on $W$. At 73.2 the capped ratio was about 4.0 cold versus 1.16 warm with respective gap limits above 2.24 and 2.25. The early cold ratio at .03 was below 1.189. All eight registered directions passed. Only lower limits for the colder late state (3.462 and 3.491) transfer directly to full ratios. The paired cold shift was .043 with descriptive jackknife error .088. No inherited shift crossed .15. This establishes neither convergence nor a cause for the earlier warning. Overlaps near .50 and .0045 show how unequal relaxation can be at equal time.

A simulator can be tested by generating two ensembles from the same set of positions and reporting both totals. It may achieve sufficient reach with pairwise forces alone. What the observations constrain is how widely, and how densely within regions, a stochastic influence can be expressed by the time we observe it.

[1] Widmer-Cooper et al. (2004). [2] Berthier and Jack (2007). [3] Jung et al. (2023). [4] Mahajan et al., arXiv:2610.38375. [5] Donati et al. (1999). [6] Kob and Andersen (1995). [7] Bapst et al. (2020), with correction and data. [8] Carlen et al., arXiv:0705.3729. Full references in the Supplement.

----GPT
