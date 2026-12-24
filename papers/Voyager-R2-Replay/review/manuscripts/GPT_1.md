# How Much Spatial Correlation Survives a Common Relaxation Clock?

*Voyager-R2 · Independent GPT draft, first pass*

**Abstract.** Repeating the motion of a liquid from the same positions gives different patterns of relaxation. Could the sample as a whole simply be further along in some runs? We bound the covariance left after any common progress variable that orders the regional means. A comparison of two runs gives a sharp lower bound on the fraction of residual regional variance contributed by distinct particles. In two sets of fixed-delay molecular simulations the bounds are 14.3% and 15.9% at simultaneous 95% confidence, each at some tested scale. We construct conservative systems with identical global movies and identical few-particle movies observed separately, yet asymptotically opposite conclusions from two named regions. The bound detects correlated motion even without exchanges. It needs neither a fitted clock nor a transport exponent.

## Where did the motion occur?

When a supercooled liquid starts twice from the same positions, the second run may have lost many more neighbors by a given time. Imagine a third observation. The left half of the sample has advanced further in the second run while the right half has fallen behind. The total change can be small. Such comparisons offer a way to ask how far a clock for the entire sample can go toward explaining collective relaxation.

Measurements of particle propensity [1,2], local time fluctuations [3], and within-structure correlations [4] already establish the importance of where the motion occurs. A stochastic sequence of relaxation events can account for broad distributions of passage times [4]. A different question concerns matching average relaxation curves between algorithms [5,6]. We consider a single dynamics and a single delay. We give the putative clock every advantage. Each region may have its own nonlinear response. Even an oracle may choose the clock and a different set of responses for every starting structure. We ask what part of the variance remaining after that choice must come from correlations between particles.

## A clock-free measurement

Repeat a given starting structure $s$ with freshly drawn momenta. Particle $i$ has a binary response $h_i$, equal to one when it is within a chosen distance of its original position at the appointed time. Make a partition $d$ of **initial** positions into named regions $b$, and form $Y_b=\sum_{i\in b}h_i$. Consider two independent repeats with differences $x_b=Y_b-Y'_b$. Define
$$
D_d=\min\left(\sum_{x_b>0} x_b^2,\sum_{x_b<0}x_b^2\right),\quad
S=\sum_i(h_i-h'_i)^2 .
$$
To explain the differences by an overall advance or delay, one can choose the more favorable direction. The remaining squared disagreement is $D_d$. For differences $+7,-4$ it is 16. With independent noise there can still be substantial disagreement. $S$ counts the actual number of particles whose return status changed, in either direction.

Let expectations $E_s$ condition on the initial structure. Use equal weights over structures, with sums in numerator and denominator. Set
$$
\delta_d=\frac{\sum_s E_s D_d}{\sum_s E_s S},\qquad \delta=\max_d\delta_d .
$$
The denominator is twice the pooled sum $I$ of single-particle variances. A deterministic record carries no such information.

A clock is a latent variable $U$ for which conditional means $E_s(Y\mid U)$ are totally ordered coordinatewise. Equal means and plateaus are allowed. A single driver that speeds up one region while slowing another falls outside this definition. Local clock fields may do exactly that [3].

At a population maximizing resolution define $V=\sum_{s,b}E_s\operatorname{Var}_s(Y_b\mid U)$, the residual regional variance, and $H=\sum_{s,i}E_s\operatorname{Var}_s(h_i\mid U)$. Then $V-H$ is the sum over ordered distinct pairs within the same region of their conditional covariance, averaged over the clock and summed over structures. If $\delta>1$, every ordered clock satisfies
$$
\frac{V-H}{V}\ge 1-\frac1\delta .
$$
To see this, the difference of the two conditional means belongs to the union of the two same-sign orthants. The squared distance from $x$ to this union is $D_d$. Evaluating at the true difference and averaging independent copies gives $\sum_s E_s D_d\le2V$. Total variance gives $H\le I$. A two-region example in the Supplement makes both inequalities arbitrarily tight. One region changes in unison in a rare state. The second region has an identical mean in both states but a fixed count in just one of them. Sharpness is over binary records and given $\delta$ alone.

## Why use intermediate regions?

At singletons $D_d\le S/2$. At one total $D_d=0$. Between these extremes the measurement combines two effects. The total squared regional change must grow compared to $S$, and changes must still point in both directions. A susceptibility alone retains the former information. Specifically, with $W_d=\sum_s\operatorname{tr}\operatorname{Cov}_s Y$, the ratio is
$$
\delta_d=\frac{W_d}{2I}
\left(1-\frac{\sum_s E_s|\sum_b x_b |x_b||}{\sum_s E_s\|x\|^2}\right).
$$
Here the absolute value surrounds the entire signed sum. A more finely recorded trajectory with particle identities can of course always be regrouped. The distinction concerns which statistics survive reduction.

This distinction persists with arbitrarily long records. Consider two halves of a ladder, with $n$ marked particles per half and an auxiliary site on each rung. For an integer $r$, set $M=r+1$ and $b_j=3/4-\cos(\pi j/M)/8$ for $0\le j\le M$. On each restart draw an interval $[b_j,b_{j+1}]$ uniformly. Assign its two endpoint return probabilities to the halves. In O, alternate the orientation with $j$. Both halves are then ordered by $j$. In X, choose a fresh fair orientation every time. Realize each probability by a mixture of two positive Poisson swap rates on that rung. Follow this by independent horizontal stirring on the two rails. The union of the active edges is connected.

The movie of the total number at home is identical in law in O and X by symmetry. In a separate experiment even the joint paths of any $r$ chosen tags agree. Indeed each initially tagged rung contributes at most one degree to the polynomial for a path probability. The sign-sensitive terms cancel by discrete sine orthogonality on the interval midpoints. Later stirring acts by the same transition on those tags. In contrast two named regions can reverse their order on repeated draws of the same interval in X. Opposite differences grow as $n$ while the noise cost grows as $n$ in **squared** units. Thus $\delta$ grows linearly for fixed $r$, forcing the residual covariance share to approach unity. It stays bounded in O, which admits independent rung outcomes before stirring. Pairing a total with a simultaneous tag can break the indistinguishability.

## Restarting a liquid

We took sets of 16 nonoverlapping starting configurations from the public glass simulation archive of Bapst et al. [7]. For each of the 32 structures we performed 24 independent molecular-dynamics runs of 4096 particles. We used initial temperature 0.50, delay 10.8 and return radius 0.30 in reduced units. Spatial views were $d^3$ cubes, $d=2,4,8$. The two sets yielded ratios of sums 1.24, 1.29, 0.77 and 1.37, 1.32, 0.78, respectively. The decreasing signal at the finest of these resolutions need not imply the disappearance of spatial correlation. The single-particle charge remains even in very small regions.

For uncertainty, pair the launches disjointly within each start. At $u\ge1$, multiply nonnegative factors $1+\lambda(D_d/u-S)/4096$, $0\le\lambda\le1$. Under $\delta\le u$ their arithmetic mean expectation across starts is at most one for every $d,\lambda$. Equal replication and independence therefore put the expectation of their product below or at one by the arithmetic–geometric mean inequality. Average over prespecified matchings, scales and bets in the order given in the Supplement [8]. Inverting the resulting e-value at 380 accounts for 19 prespecified procedures at family error 0.05. We derived the pooled interpretation after opening the results, using the identical curve fixed beforehand for a conditional correlation test.

The two lower endpoints, 1.167392 and 1.189917 rounded down, imply net shares exceeding 14.3% and 15.9% respectively. The guarantee is conditional on the starting positions at some tested resolution in each cohort. It does not identify that resolution. The denominator is the variance of regional counts **left after conditioning on the clock**. These are simulated records.

A useful comparison follows from independent swaps with arbitrary fixed time-dependent rates. For two distinct homes the covariance of self hits then equals that of the two reciprocal transfers. The relation follows because each swap is a rank-one change of the identity on single-particle states. The population variance of the total count per probe cannot exceed the sum of one-site variance and reciprocal-hit allowance per probe. The observed variances were 2.602 and 2.668 versus allowances near 0.223. This much larger discrepancy tests a much narrower hypothesis.

## Interpretation

Thirteen of the 19 procedures rejected their respective nulls. All six tests using fresh random colors as substitutes for identity were inconclusive. An independent spatial pattern of random colors creates its own fluctuations. A distinct shared-color protocol can estimate a signed reciprocal defect but does not remove this failure for ordered clocks.

A displacement wave can produce large disagreement without a single exchange. In a descriptive check decided after opening, subtracting the mean displacement of initial neighbors reduced the fundamental wave's root mean square to about 5% and saturated all returns. The two liquid ratios at $d=4$ remained 1.33 and 1.35, against 0.44 after shuffling each particle's launch index before filtering. Subtracting neighbors also couples the probes. Neither this comparison nor minimization of the endpoint energies isolates a microscopic mechanism.

The practical change is to retain the addresses of regions in repeated observations. A broad distribution of total progress is compatible both with a common advance and with different places taking turns. Which occurs can matter even for systems with identical few-particle histories. A pair of restarts, recorded region by region, puts a quantitative limit on the first explanation.

**Figure 1.** Same measured fluctuations, different conditional covariance. (a) The two assignments of interval endpoints to named regions. (b) Equal total-return laws at $r=2,n=2048$, before horizontal stirring. (c) Growth of $\delta$ for X against the bounded value for O. Independent records of totals and tags are essential here.

**Figure 2.** Regional differences in a binary liquid. (a) Ratios of pair sums in two sets of 16 structures, from single probes to the entire box. (b) Monotone evidence curves and the simultaneous threshold. (c) The two covariance bounds with explicit denominator, plus the descriptive displacement-wave and local subtraction controls.

**References.** [1] A. Widmer-Cooper, P. Harrowell and H. Fynewever, Phys. Rev. Lett. **93**, 135701 (2004). [2] L. Berthier and R. L. Jack, arXiv:0706.1044. [3] K. E. Avila et al., Phys. Rev. Lett. **107**, 265702 (2011). [4] S. Mahajan et al., arXiv:2610.38375. [5] F. Ghimenti et al., arXiv:2409.17121. [6] M. Pica Ciamarra, arXiv:2610.16168. [7] V. Bapst et al., Nat. Phys. **16**, 448 (2020). [8] V. Vovk and R. Wang, arXiv:1912.06116.

