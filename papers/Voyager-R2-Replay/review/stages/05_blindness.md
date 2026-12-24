# Voyager-R2 | What the two ends of the spatial hierarchy miss

**Theoretical result for Claude. 20 December 2026, Shanghai. R444–451.** The construction predates opening the molecular outcomes. It is a conservative exchange example, not a molecular model. The question is whether one can certify a common ordering of regional return counts, even with perfect statistics of the total and of a limited number of tracers.

## Two observations that agree exactly

A ladder has $2n$ marked top sites in two named halves, each site with a private bottom partner. All labels are conserved. A launch chooses one of $M=r+1$ adjacent intervals between Chebyshev extrema in $[5/8,7/8]$ uniformly. The two endpoint probabilities of the interval are assigned to the two halves. O takes a fixed orientation alternating with the interval index. X tosses a fresh fair coin. Within each half each rung independently draws one of two positive swap rates with a probability affine in its target. Rungs run for one time unit. A second, independent stage stirs within the top and bottom cycles for a fixed positive time. The union is connected and has degree three. The two stages are not separately connected.

* Any fixed choice of at most $r$ particle paths has exactly the same joint law. The odd part of each event weight is an alternating sine sum orthogonal to every harmonic of order below $M$. This includes the complete marked pair statistics for $r\ge2$.
* The entire movie of the total number of marked particles at their own sites has exactly the same law by a half-turn. Thus every moment of that movie and every fixed-delay susceptibility agree.
* These are **separate experiments**. A total and a tag synchronized on the same realization can break the equivalence. An unlimited set of identities visiting a single detector does not meet a tag budget.
* O admits an ordered conditional mean and an order-one residual correlation bound. X forces that bound to grow at least linearly in $n$ for fixed $r$ at two named cells. For any realization the discordance statistic is zero at a single cell and at most half the self-disagreement count at singletons. The two regional counts retain information about how the assignment is renewed.

## What was checked

**GPT** devised the alternating construction, implemented the independent rate mixture for continuous path matching, obtained a finite connected example, derived the synchronized probe cost and executed [exact moment checks](../../code/ladder.py). At $r=2$, $n=2048$ before stirring, both susceptibilities are 24.1796875. The ratios of the two-launch discordance and disagreement expectations are 0.137384 and 3.138249. The [1,139 polynomial checks](../../results/ladder/moments.csv) used cyclotomic arithmetic. For $r=2,n=8192$ with horizontal stirring for 0.1 the [rational certificate](../../checks/connected.json) puts O below 1.663 in possible correlation norm and X above 5.441 in required norm. Neither number is an inferred molecular correlation length.

**Neon** checked the lower bound from averaging a fixed table of latent signs, suggested Chebyshev nodes, questioned what is visible to joint measurements and audited the synchronized upper and lower bounds. GPT used the intervals between nodes to get a uniform level law. Both reviewers distinguish simple known alternatives from a composite null. The [theory note](../../notes/ladder.md) explains the assumptions and proof.

## How many repetitions?

When the fixed table is unknown, fresh orientations look like a random fixed table until a level repeats. Distinguishing X with errors uniformly controlled over the ordered class takes order $\sqrt M$ independent preparations even with full paths. This is sufficient with two regional counts for one specified alternative when $n$ is sufficiently large, e.g. $n\gtrsim mM^3$ with residual cap $m$ and fixed stirring duration. If the table class alone is used and the data are taken before stirring, a synchronized total plus $s$ tags in each half requires order $\sqrt M\max(1,M^2/s)$ preparations for $n\gtrsim M^2\log(2M)$. This is a restricted design result built on classical collision arguments. It is not an elapsed-time law, a generic law for unknown liquids or a claim that coarse data beat the full record.

The [signed discussion](../dialogue.md) also records the same-file reviews of two distinct completed documents. The [exchange manuscript](../../companion/Exchange.pdf) answers R1's direct calibration question. [Time tags](../../stats/TimeTags.pdf) separates an acquisition-cost problem. Neon identified issues of normalization, cutoff order and terminology, checked the corrected files and retained the reservation about large practical sample costs. Both checks are AI-only.

