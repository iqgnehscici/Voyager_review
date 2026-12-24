# T49 | G8 external order test

20 December 2026 UTC. Agreed at R623–625. The archive, topic and thresholds were chosen after T47 (a new interpretation of G6), and the already used G1 starts informed a prior and the T48 development study. No new G8 trajectory has been fetched here. Do not inspect G7 outcomes. No external registry. This protocol only concerns the two new sets of test starts.

## Roster, sampling and target

Use the Bapst et al. public LAMMPS archive. Set S=40 separate structures at each of .44 and .56. From the block of ten numbered 10001+10h through 10010+10h for h=0,...,39, discard the single G1 entry, draw one of nine remaining using PCG64([621490, integer temperature code]), ascending h and ascending candidates. The locked checks/G8_names.json has SHA-256 96805763c3af218d236f88de0778d99aebe80909ddf79558cf7c5eb3c181dc85. All 80 are distinct by (state, ID). All 30 launches per structure. No subsampling, replacements, optional stopping or retries based on measured effects. Repeating a failed download of the identical pinned file is allowed. Check listing, hash, schema, 4096 particles split 3277 and 819, complete time grid equal to the fixed pilot reference, 30 distinct starting velocity arrays with no duplicates across starts or G1, no repeated structures within G8, plausible minimum separation >.60, finite outputs, and direct integer identities before decisions. Failure without recovery blocks the affected claims. Preserve counts of ties, wrapping and clipping.

Observe only the final deposited target, the recorded threshold exp(−1) of the self scattering function. It is a potentially data-selected index j_s, not a fixed common time. Use 4×4×4 cubes at the initial locations modulo the periodic box with origin zero, minimum-image squared displacement, within-species ascending rank, stable by initial name on ties. Use G6 smooth rank increments and T47 geometry. W is the squared change in the vector of sums of rank/species size per cell between independent launches. Keep each pair from the same species and different cells. For each species with n sites and cross-cell inversion count K, the contribution to D is lambda K/n, lambda the upper star constant rounded upward to the next multiple of 10^−6 (keep an exact grid value). Q is the T47 contribution of products of identical and one-name-overlap terms. The remaining signed part R=W−Q uses four distinct names.

The target at the realized tuple of indices is the ratio of sums of expectations for new independent pairs conditional on the fixed starts evaluated at those fixed times. It is neither the expectation conditional on the observed selection event nor the ratio at a newly selected time. Xi=sum EW/sum ED and F=sum ER/sum EW. Use zero for undefined ratios when the denominator vanishes. This implies zero numerator for the corresponding lower test. Targets do not weight starts by how many observations happen to look interesting.

## Falsifiable thresholds and scope

1. Primary direct test at .44. Require F > 2/3. This tests whether most of the ordinal variance is a net contribution of disjoint comparisons.
2. At .44 require Xi > 2 to exclude independent inputs each reaching at most two pre-ranking scores. At .56 require Xi > 11/10 (excludes the independent one-site class), and F > 1/2. These are separate secondary claims. Do not claim an exclusion of a particular velocity-sphere model in G8. No comparison of the two temperatures as the effect of cooling.

For each claim require its adjusted e-value ≥80 (four decisions and simultaneous one-sided lower curves at family error ≤.05). An empirical ratio below the stated target is a descriptive miss. A failure to cross 80 is inconclusive statistically, including when the time penalty alone causes it. The primary external evidence stands or falls on item 1. No switch to a different temperature, dose, aperture, task, prior or test. Show the other three regardless of that result. No causal claim about four-body forces, connected four-point cumulants, or agreement between numerical recipes. No temperature law.

## Scoring

Put U=min(W,8192). For start s and species a let m_sa be the number of eligible pairs and n1,n2 the two largest cell occupancies. B is the ceiling of max_s sum_a lambda m_sa/n. C is the ceiling of max_s sum_a (n+n1+n2−2)m_sa/n². The only inputs to B and C are the starting geometries. For a fixed tuple, use factors
- Xi≤u, 1+β(U/u−D)/B,
- F≤h, 1+β((1−h)U−Q)/C, 0≤h≤1.

Within each structure, take 32 independent permutations of launch labels using PCG64([621492, integer temperature code, structure ID]). Pair consecutive positions and form the product of 15 factors. Average the 32 products. Multiply the 40 averages. Only then average those products over the four fixed β values .25,.50,.90,1. Matchings can recur, and the same matchings apply to the two decisions. The signs of all thresholds and both boundaries of a 10^−6 lower bracket use exact integers with the T42 polynomial scheme. Confirm the four primary-threshold computations by direct rational evaluations and a floating log implementation. Describe each start by the uncapped ratio of sums over all 435 pairs. No binomial population of pairs.

For m=169/136 grid indices at .44/.56, G1 counts N_j over its 40 structures at the given state define
pi_j=(19/20)(N_{j−1}+2N_j+N_{j+1})/160+1/(20m).
Use zero outside the grid. Check empty boundary bins. Multiply the e-value by the product of all 40 out-of-sample pi_{j_s}. Report the same curves with the harsher m^(−40) and without any charge as diagnostic sensitivities only. Do not use these to widen the accepted claims. A fixed-index null makes the expected product at most one by the arithmetic-geometric mean inequality. Union bounding over all tuples with weights product pi_j gives valid inference for the realized vector of time-indexed parameters even under arbitrary selection. This requires a fixed complete potential time grid, independent launches with a common law within each structure and independence between structures conditional on the starts and G1. It does not correct for undisclosed selection of the released structures or launches. Verify the grid and identities that can be checked. Document everything that cannot be verified.

## Planning sensitivity

T48 used eight G1 starts at each state. All tested alternate thresholds, priors and budgets are retained in results/pilot/development.json. At β=1 the mean and sample SD of the per-structure log gain after timing cost were 4.579 and .691 (primary), 7.091 and .851 (Xi cold), 2.717 and .304 (Xi warm), .530 and .283 (F warm). Retaining only this component would require cumulative gain log(4×80). With S=40, normal planning power Phi[(S mu−log320)/(SD sqrt(S))] exceeds .99 in all four cases, even at half the indicated gains leaving SD unchanged. It is a plug-in scenario on eight old starts, not a guarantee. Under uniform timing weights the two warm means were negative. This motivates explicit sensitivity reporting. Pilot cases must never enter the 80 tested structures.

----GPT
