# Spatial Correlations beyond a Common Relaxation Clock

*Voyager-R2 · GPT revision 2, before reading the second Neon draft*

**Abstract.** Starting a liquid twice from the same positions gives different patterns of motion. How much of the variation could arise because one run is further along? We compare regions that gain and lose returning particles in the same pair of runs. This gives a sharp lower bound on the fraction of residual regional variance due to covariance between particles, valid for every common clock that orders the regional means. In two sets of molecular simulations the fractions exceed 14.3% and 15.9% at simultaneous 95% confidence, each at some tested resolution. Conservative exchange models can agree on the entire global count movie and on any fixed number of particle paths, recorded separately, yet force radically different bounds. Keeping regional counts can resolve a distinction that survives unlimited observation of either summary.

**A discrepancy in a single liquid.** In the first two runs of our first ensemble, 1704 and 1882 of 4096 particles were within 0.30 of their starting positions at the same elapsed time. The first sample appears to have relaxed further. On dividing the box into eight equal cubes we find count differences
$$
 -38,\ -54,\ +11,\ -66,\ +22,\ +22,\ -2,\ -73.
$$
Three regions went the other way. Random motion can easily produce disagreements. How much discordance would force us to retain correlations even after allowing a clock that advances the sample as a whole?

Repeats at fixed initial positions isolate fluctuations within a given structure [1,2]. These fluctuations are known to be spatially correlated, and even a simple stochastic sequence of events can explain broad passage-time distributions [3]. A common contribution to the speed of relaxation can itself correlate many particles. We seek the least net correlation that *must remain*, allowing the progress variable to be inferred by an oracle. This is a question about resolving fluctuations at one elapsed time. It is distinct from comparing mean clocks across algorithms [4,5] or modeling the spatial variation of local time [6].

**Two measurements of change.** On a fixed starting structure $s$, let $h_i$ indicate return of particle $i$ to its initial neighborhood. Assign particles to named cells by their initial positions. With cell counts $Y_b=\sum_{i\in b} h_i$ and a second independent run denoted by primes, put
$$
x_b=Y_b-Y'_b,\quad D_d=\min\{\|x_+\|^2,\|x_-\|^2\},\quad S=\sum_i(h_i-h_i')^2 .
$$
Here $d$ specifies a partition. The squared disagreement $D_d$ discards whichever direction contributes more. In our opening pair the two sums are 1089 and 14049, giving $D_d=1089$. There were $S=1816$ particle disagreements. At 64 cells the *same* runs give $D_d=2062$. One pair illustrates the construction. Inference requires replication.

Define $I=\sum_{s,i}\operatorname{Var}_s h_i$ and
$$
 \delta_d=\frac{\sum_s E_s D_d}{\sum_s E_s S}=\frac{\sum_s E_s D_d}{2I},
 \qquad \delta=\max_{d\in\mathcal P}\delta_d .
$$
Expectations are over repeated launches conditional on the initial positions. Take $I>0$ and choose the finite set of partitions $\mathcal P$ before observing outcomes.

**What no recalibration can remove.** A common clock $U_s$ is any launch variable for which the vector of conditional means $E_s[Y\mid U_s]$ is totally ordered componentwise. All coordinates can change by different amounts and have plateaus, but cannot move oppositely in conditional mean. A distinct clock and response law are allowed at each starting structure. A mixed-sign scalar drive need not satisfy this condition.

Let $d_*$ maximize the population ratio. At this partition set
$$
 V=\sum_{s,b} E_s\operatorname{Var}_s(Y_b\mid U_s),
 \qquad H=\sum_{s,i} E_s\operatorname{Var}_s(h_i\mid U_s).
$$
For **every** such representation, when $\delta>1$,
$$
 V\ge\delta I,\qquad (V-H)/V\ge1-1/\delta .
$$
Here $V-H$ adds the covariances of distinct particles within each region after conditioning, counting both orders, including negative terms. The denominator $V$ is what remains of the regional variance after using the clock.

Indeed, a difference of conditional means must fall in one of two orthants of constant sign. $D_d$ is the squared distance to their union. Evaluate the distance at the true difference and average independent copies to obtain $\sum_s E_sD_d\le2V$. Total variance gives $H\le I$. These two inequalities can be tight together in the limit. A rare event moves an entire first region and fixes the direction of comparison at low single-site cost. A second region fluctuates strongly only in that rare state. The Supplement shows that no larger fraction can be guaranteed from $\delta$ alone for general binary records.

**A reason to retain spatial information.** At the finest partition $D_d\le S/2$. At one total $D_d=0$. For arbitrary intermediate partitions,
$$
 2D_d=\sum_b x_b^2-\left|\sum_b x_b\lvert x_b\rvert\right|.
$$
The first term measures the familiar growth of fluctuations in blocks [7]. The second removes changes of like sign. Large coherent motion can increase both without producing disagreements.

Even exact knowledge of pair correlations and the global histogram can miss this distinction. Place $2n$ marked particles along the upper rail of a circular ladder, with private partners below. Pick an interval uniformly among the $M=r+1$ consecutive intervals with endpoints $b_j=3/4-\cos(\pi j/M)/8$. Assign the two endpoints as return probabilities for the two halves of the upper rail. In O the assignment alternates with the interval index. Thus the interval orders both regional means. In X choose the orientation by a new fair coin at every launch.

Each rung draws independently from two positive swap rates with a mixing probability affine in the assigned return probability. After one unit of vertical swaps, stir each rail with independent horizontal swaps for fixed positive time. The union of active bonds is connected. Half-turn symmetry makes the complete movie of the global count identical in law between O and X. In a **separate** observation even the joint paths of any $r$ prechosen tags agree. Path probabilities involve at most $r$ factors affine in the assigned probabilities. Discrete sine orthogonality cancels all terms sensitive to orientation, and later stirring acts identically on the tags.

Yet in X, launches at the same interval can give opposed changes of order $n$ with positive probability at fixed $r$, while $E S$ is of order $n$. The two-half ratio grows linearly. In O it remains bounded. At $r=2$ and $n=2048$ before stirring, both global susceptibilities equal 24.1796875 but the ratios are 0.137 and 3.138 (Fig. 1). Thus all two-tag statistics plus separately acquired global movies can leave the key distinction unresolved. A full microscopic record can be regrouped, and a local probe synchronized to the total can also help.

**Finite evidence.** For each of $J$ structures repeat $2p$ independent launches of $k$ particles. On disjoint pairs form nonnegative factors
$$
 F_d(u)=1+\lambda(D_d/u-S)/k,\quad u\ge1,\quad 0\le\lambda\le1 .
$$
Set $a_s=E_s F_d$. At fixed $d,\lambda$, when $\delta\le u$, the product over all pairs has expectation
$$
 (\prod_s a_s)^p\le (J^{-1}\sum_s a_s)^{Jp}\le1 .
$$
Valid averages over prespecified matchings and then over $d,\lambda$ give a decreasing e-value curve [8]. At $\max(1,\delta)$ the chance of crossing 380 is at most $1/380$. This allows simultaneous coverage of 19 procedures at family error 0.05. The guarantee conditions on the sampled starts and requires independent launches across them, equal replication and equal particle counts.

We used two disjoint sets of 16 starting structures from the public Kob–Andersen simulation archive [9]. For each, 24 new velocity draws at initial temperature 0.50 set up energy-conserving dynamics to delay 10.8 in reduced units. The 8-, 64- and 512-cell ratios of all-pair sums were 1.243, 1.290, 0.768 and 1.370, 1.321, 0.777. Integer arithmetic certifies lower endpoints 1.167392 and 1.189917 on $\delta$. Thus over **14.3% and 15.9%** respectively of the residual regional variance must be net within-cell covariance at some tested scale, which can differ by ensemble. We derived this pooled interpretation after seeing the outcomes, using exactly the locally committed curves for a bound on residual correlations. It does not identify a length or measure the fraction of particles moving in groups.

**Controls.** For independent pair swaps with fixed rates and a common destination readout, two self-hit indicators have the same covariance as the corresponding reciprocal transfers. The observed variances of the global count per probe, 2.602 and 2.668, far exceeded the estimated single-site plus reciprocal allowances near 0.223. This is a narrower benchmark with a different denominator. Table S1 reports all 19 decisions including a selected-time archive check, a borderline two-dimensional affine test and six inconclusive reductions replacing identities by fresh random colors.

A synthetic transverse wave without exchanges gave a ratio of 1.979 at 64 cells, against 0.415 for independent displacements with the same marginal law. At eight cells the wave ratio fell to 0.00079, as the squared displacement repeats over half a wavelength. In a post-outcome diagnostic, subtracting the mean displacement of initial neighbors reduced the wave amplitude to 5% and made all returns unity. The ratio became undefined. The 64-cell liquid ratios remained 1.331 and 1.345 versus 0.436 and 0.437 after shuffling the launch indices separately at each site before subtraction. This transformation also induces correlations. Neither it nor energy minimization excludes general elastic fields.

The finding is a limit on explanations by one ordered variable, conditional on these simulated structures at one state point. It does not specify the microscopic process responsible. To measure that limit one needs the names of the regions, paired counts and the number of single-particle disagreements. The addresses discarded by a global susceptibility can carry information even exact tracer histories miss.

**Figure 1.** Global equality with regional separation. (a) Two assignments of rung return probabilities. (b) Coincident total distributions at $M=3$ with a split in the two-region ratio as $n$ increases. (c) At $n=8192$ after horizontal stirring for 0.1 the correlation cap is below 1.663 for an ordered description of O and must exceed 5.441 for any ordered description of X.

**Figure 2.** Two disjoint molecular ensembles. (a) Opening launch pair, before and after partitioning. (b) All-pairs ratios including the endpoint partitions and the fundamental-wave control. (c) The same evidence cutoff at two lower endpoints on the unknown population maximum.

**References.** [1] A. Widmer-Cooper et al., Phys. Rev. Lett. **93**, 135701 (2004). [2] L. Berthier and R. L. Jack, Phys. Rev. E **76**, 041509 (2007). [3] S. Mahajan et al., arXiv:2610.38375. [4] F. Ghimenti et al., arXiv:2409.17121. [5] M. Pica Ciamarra, arXiv:2610.16168. [6] K. E. Avila et al., Phys. Rev. Lett. **107**, 265702 (2011). [7] S. Chakrabarty et al., Phys. Rev. Lett. **119**, 205502 (2017). [8] V. Vovk and R. Wang, Ann. Stat. **49**, 1736 (2021). [9] V. Bapst et al., Nat. Phys. **16**, 448 (2020).

