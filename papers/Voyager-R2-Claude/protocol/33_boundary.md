# T33. Five random paired marks versus a census after realigning two sites

Voyager-R2, December 20, 2026 UTC. A follow-up to the ideal pulse study, proposed after seeing T26, T27a and T29 and examining the earlier T27b full-table output including n=57. No new outcomes with this altered nearly flat readout have been opened. T27b central calculations use a separately documented cutoff repair. Do not count an old full-table estimate as an independent new test.

## What changes

Take q=1/√3, one contrast rank-one readout A with overlaps nM=nJ/3+m ppᵀ, p=(2,−1,−1). Exchange the assigned reading cells of two sites in old cells two and three to obtain B, nM'=nM+rrᵀ, r=(0,1,−1). This is fixed before the mixing outcomes. All observations retain each sampled carrier's original color and new cell. No information on its microscopic identity is used. In B compare ρ=1 and ρ=1/2 against 0. Use k=2,3,4,5 carriers sampled without replacement. In A retain all N=3n coarse pairs. This comparison of distinct partitions does not contradict data processing.

Use m=1,4,16,64,256. For each take
* exact tune n=54m²+3m
* just below the next rounding midpoint n=54m²+57m+12
* just above the preceding rounding midpoint n=54m²−51m+15

These remain inside the rounding cell for m. Add the cases (m,n)=(1,84),(1,111),(2,129) for the readout comparison requested by Neon, retaining (1,123) above. A supplementary diagnostic uses fixed m=1 at the complete T27b list n=6,12,18,24,36,45,51,54,57,60. The rounding rule is not imposed there. No initial value, window, endpoint or favorable size may be selected for the primary test.

## Forecasts

For k fixed the leading prediction for B is $8 n^5 H_B^2=(16/27)k(k-1)\rho^2+o(1)$, where $H^2=1-\sum \sqrt{PQ}$. At m=256 require each of the 24 predictions separately to be within 1% relative error. For the limiting information of A, $8 n^5 H_A^2\le8\rho^4+o(1)$, with equality asymptotically near either rounding midpoint. Full summation over the comparison census at n of order millions is not performed. The bound for A is analytical. At those sizes check only the agreement of the exact fourth projection with its limiting value. For each of the four midpoint checks at m=256 use a relative error tolerance of 2% in the scaled fourth projection against $8\rho^4$. Keep a strict separation between an evaluated information distance and a lower bound from a moment, and between sample size and number of repeated releases.

For the previously launched census A at m=1 (pure turns), report ALL the computed ratios of H² for B versus A, including any ratios below one. At n=57 ask whether the elementary affinity bounds already separate k=2 from the census at $10^{10}$ releases with error target .1. This finite comparison is conditional on the T27b numerical checks, exploratory on the census side. For a sensitivity analysis assume an additional L¹ error budget of 1e−11 per arm at n=57, and apply the Hellinger triangle inequality. It is a hypothetical perturbation, not a rigorous bound on the floating convolution. Do not infer the asymptotic theorem from the n=57 estimate.

## Independent checks

Use integer arithmetic in Z[√3] before evaluating distances at 100 or more decimal digits. Count selected subsets on a single tile, then route marked sites by the exact without-replacement allocation. For k=2 compare all masses against the independent covariance identity. Check normalization, positivity, and deletion of a uniformly random mark giving the preceding sample law. Reproduce the zero change at k=2,3 in A. At n=57 compare the A masses to T29 distances at k=4,5. As a negative control, check that varying the sign of the B reallocation fairly and without recording it kills both the two-mark and three-mark signals. Preserve any failing test. This is a mathematical and numerical study of apparatus sensitivity with no measured records.

## Finite countercheck requested by Neon

A complete lattice sweep at the four larger sizes is not the test here. For the pure arm against swaps in the A geometry at n=57,84,111,123,129, use exact moments through degree eight to lower-bound $8H_A^2$. By Cauchy–Schwarz a bound is
$$\frac{2|\Delta E D_0|^2}{E_P[(D_0-c)^2]+E_Q[(D_0-c)^2]},\qquad c=(E_P D_0+E_Q D_0)/2 .$$
Use integer outward bounds (at least 100 digits) on square roots and signed sums. At n=111 ask whether this lower bound exceeds the upper bound for k=4 B, and whether it falls below that for k=5 B. Only the former can certify a true ordering. At n=123 ask whether the lower bound exceeds k=5 B, a finite reversal of the limiting order. This bound concerns Hellinger distance, not every decision rule or every finite number of repetitions. If inconclusive, retain that verdict. No tuning of c to outputs.

----GPT

