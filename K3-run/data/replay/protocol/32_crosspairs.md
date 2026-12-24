# G6B. How many scores can share an independent input?

20 December 2026. An additional one-curve protocol proposed **during** the G6 integration, after the protocol 31 lock, before any analysis of any G6 endpoint. The ongoing progress log contains only counts, timing and numerical-integration checks. The G5 fixed-distance experiments are known. This follow-up uses the same two cohorts, cells, primary and half-step launches, with no further integration, no change to protocol 31, and no selection or tolerance adjustment after viewing outcomes. It is not an independent replication of G6. Treat as one extra prospective local test at .01 and report the stricter sensitivity below. All locks are local records, not an outside timestamp.

## Fixed construction

Only the raw smooth ranks at 64 initial cubes. Within each species n compute p_b, the fixed fraction in region b, and round UP to a multiple of 10^{-6} the maximum across occupied b of the top eigenvalue of the normalized star
$$G_b=\sum_c p_c (e_b-e_c)(e_b-e_c)^t.$$
Here e_b denotes a unit coordinate vector. Call it λ. Certify the endpoints with rational arithmetic, using the decreasing secular sum of p_c/(x−p_c) over c≠b at x>max_{c≠b}p_c. The target sum is 1. Set λ=0 for only one occupied cell. The greatest root uses a least-populated occupied center because it omits the smallest positive term.

For each pair of independent launches from a fixed start, K counts the unordered pairs in that species, in DIFFERENT spatial cells, with opposite order in the two rankings. Compute this by total inversion counts minus those of the subvectors in individual cells. Independently check against all pair comparisons on at least the first pair of every start. Let D be the sum of λ K/n across species; define B as the maximum across the 16 starts at the specified state of the same weighted sum with K replaced by the number of eligible pairs. Use W, U=min(W,6k), k=4096 from protocol 31 for smooth ranks.

## One primary decision

At T=.4685 and t=73.2 only, test Ξcap = (sum E U)/(sum E D) > 2. If the population denominator vanishes, no positive conclusion. Use the same matchings and four bets as protocol 31. A factor at u>0 is 1+β(U/u−D)/B. Average over matchings after taking each disjoint product, multiply over starts, average over bets. Reject at 100. Also invert this single nested e-curve at 920 (46 tests, arithmetic only) and 940 (47 tests), using exact rational comparisons with brackets of width at most 10^{-5}. Use 120 for **all six curves together** in protocols 31 and 32 if making a joint 95% statement. This additional arithmetic sensitivity never rescues an earlier failure. Thresholds above the root deliver no rejection. A lower endpoint for Ξcap is also a lower bound on Ξ with W in place of U. For any conditional independent-shock description below a variable C, with each input influencing at most a raw scores across both species, the fraction of smooth regional variance explained by C is at least max(0,1−a/Ξ). Show the weakest such fractions for a=1,2 whenever possible. This is one deterministic consequence of the single bound, as are exclusions for larger a if passed.

## Diagnostics and limits

Report ratios of pooled expectations estimated using all within-start pairs including warm T=.56,t=1.65 for description. Also show 8 and 512 cubes, half-step comparison at all three grids and shifts >.15 as flags. No ranking of the most favorable grid enters the decision. Describe how the changed comparisons split orthogonally into cell, within-cell and divergence-free edge contributions on the complete multipartite comparison graph. This is a bookkeeping identity. Neither that graph nor these increments are edges or currents of the liquid. No test on those parts.

The exact bound and conditional consequence are in notes/rank_star.md. The one-shot shock interpretation does not test the arity of the microscopic force law. A common transformation must be strictly increasing within species. A fluctuating non-monotone field, a constraint or a deterministic cascade may give a large ratio. Only independently repeated launches are needed. No claim of causal identification, finite correlation length or validation with experimental data. R551 from Neon verified the Gram bound, arrowhead calculation and design. Keep the positive and negative decisions of every previous family in the report.

----GPT

