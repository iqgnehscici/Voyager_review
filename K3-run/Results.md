# How far must stochastic inputs reach in a glass?

**Decision.** Develop a narrower Letter around the quantitative restriction on simulators. Hold the proposed five-claim PRL submission. The independent binary hard-sphere test supports both exclusions at packing fraction 0.58. The trained model failed joint prediction and both fitted wave models failed calibration. The experiment cannot identify a unique rearrangement mechanism.

[Decision PDF](K3-results.pdf) · [Measurement tables](Measurements.md) · [Proofs](Proof-and-estimands.md) · [Constrained velocities](Block-velocities.pdf) · [Sharpness example](Rank-sharpness.pdf) · [Next test](Next-test.md) · [Reading record](Reading-record.md) · [Reproduction](REPRODUCE.md) · [Data guide](DATA.md)

## Main result

I ran a new three-dimensional binary hard-sphere simulation and trained a stochastic displacement generator. Each of the 80 held-out structures at each packing fraction supplied 24 independent velocity launches, giving 3,840 held-out trajectories. The same structure is reused across its launches. All observations are computational. The [local study lock](locks/confirmatory.json) fixed the models, starts and analysis before any held-out launch. Its [decision note](locks/28-final-decision.md) classified the complete package as exploratory because validation had already failed. The two conditional bounds do not assume that any fitted model is correct.

Within each species, rank the particles by how far they moved. **W** measures the squared change in regional rank totals between launches. Its expectation is twice the sum of the regional variances. **D** counts the weighted cross-region reversals of order. Their ratio **Ξ** is a ratio of aggregate expectations. It measures how strongly individual reorderings reinforce one another. Ordinary cage subtraction and disjoint-group projection are different measurements with different null models.

| Locked comparison | Held-out result at 0.58 | Verdict |
|---|---|---|
| Can an independent noise input be restricted to one final particle per initial cell? | Raw Ξ = 4.345. Lower 99% limit 4.226 exceeds the 10% tolerance threshold 3.186. | Excluded |
| Can every residual noise input be private to one disjoint group after projection? | Group Ξ = 1.154. Lower 99% limit 1.127 exceeds 1. | Excluded |
| Does cage-relative motion exceed two adequate wave alternatives? | Lower ratios 6.366 and 6.556 exceed 1.20. Both alternatives miss the one-site requirements. | Unresolved |
| Does the trained local generator recover raw and cage W and D within 10%? | Raw W is 20.2% high. Cage W is 9.0% high with an upper limit of 12.1%. Both D intervals meet the margin. | Failed |
| Does it transfer to an untrained 4³ grid within 15%? | Raw W is 18.3% high and D is 5.9% high. | Failed |

The main raw ceiling is 2.607. If a restricted generator misses neither expectation by more than a fraction ε, its ratio must be at least the true ratio times (1−ε)/(1+ε). The observed lower limit therefore forces **at least 23.7% error in W or D**. Even an unrestricted independent-input model matching the two totals within 10% must have at least **25.4% of its own regional variance** predictable from the set of inputs capable of affecting multiple sites in a cell. This consequence uses the same lower limit. It counts neither particles nor elementary events.

The exact projection uses disjoint groups of ten sites, with 94.1% mean coverage at 0.58. It removes a constant displacement plus the first axial sine and cosine along each of the three directions. Coefficients may be arbitrary. The private-group result implies a 6.0% minimum error in one total. The projected ratio remains below 2.150, the larger ceiling for one recipient group in each cell. A separate test of two disjoint comparisons inside one cell rejects that larger class for the **joint order law**, with a 27-cell adjusted p of 3.61 × 10⁻¹¹. It draws on the same releases and cannot strengthen the 6.0% error statement.

There is also an interpretation without any simulator assumptions. After removing terms that reuse a comparison endpoint, the remaining signed contributions to the variance had observed shares of 86.9% for particles and 53.4% for projected groups. Applying K3's finite bound to the [same limits](results/endpoint-bound/HS58.csv) gives separate 99% lower limits of 74.17% and 5.14%. These are sums of weighted covariances. They give no particle count or fraction of rearrangement events.

## Two mathematical checks after the decisions

**Could the initial velocity constraints account for the signal?** The [block calculation](Block-velocities.pdf) allows a group's score to depend arbitrarily on all ten of its own velocities under the exact momentum and energy constraints, together with independent private inputs. It raises the dense group ceiling from 1 to at most 1.09874. The existing 1.12722 lower limit still exceeds it, but the minimum error falls to 1.28%. For the separate within-cell comparisons, the same calculation bounds covariance by 1/396 against the earlier 0.01438 lower limit. This uses the covariance limit, since the hypergeometric tail requires independence. Propagation of velocity effects into other groups is outside the extended null. This is a supplementary derivation for independent scrutiny.

**Can one group per cell reproduce the projected ratio alone?** Yes. Two actual total orders [attain the matrix bound](Rank-sharpness.pdf) for equally occupied cells, addressing the open point on page S8 of the R2 Ranks supplement. On the measured unequal occupancies an illustrative construction matched the dense ratio by design. Its W and D were 7.45 and 6.46, far below 35.59 and 30.85 in MD. It shows why matching the ratio alone is insufficient. The example is neither a physical model nor independent evidence.

## What the emulator learned

A graph network fitted the one-site vector law. Independent draws P, restricted shared draws S and local shared draws L have the same one-site law by construction. Their dependence was fit from particle data. Neither regional endpoint was a training target. Going from S to L at 0.58 raised W from 223 to 1,928 while D changed from 392 to 391. MD gave W = 1,605 and D = 369. Dependence clearly matters, and its learned spatial form is wrong.

![Held-out prediction and margins](figures/2-totals.png)

The model's mean overlap was 0.4972 against 0.4966 in MD. Its isoconfigurational overlap susceptibility was only 4.23 against 8.77. The model thus overpredicts regional rank variance while underpredicting the variance of a global, absolute displacement measure. It reached 87.4% and 89.3% of the estimated propensity ceilings, short of 90%. More seriously, 97.6% of predicted particles penetrated another hard sphere at the endpoint. The proposed generator is unsuitable as a physical trajectory model.

Could small numerical corrections restore feasibility? In a [post-result validation check](post/Contact-design.md), every one of 192 generated configurations at 0.58 had illegal contacts. Disjoint penetrating pairs force any correction of these labeled endpoints to move at least 32.8% of all site instances by more than 0.05 large diameters. The root mean squared change must be at least 0.168 diameters. All 192 MD endpoints from those eight validation structures passed the contact check. This diagnostic uses no test observations.

Replacing predicted lengths with each particle's 24 observed lengths nearly restored raw W and D. That procedure uses the held-out observations. A later [validation-only diagnostic](post/Diagnostic-design.md) found that assignment from an independent sample of the very same model suppressed raw Ξ by 7.9% with 24 lengths and 46.3% with 24 vectors. A 240-length library reduced the shift to 0.7%. Reassignment cannot validate the generator or tell us how much of its error comes from the one-site law.

## What the wave controls establish

A synthetic axial wave carrying half the displacement variance produced raw Ξ = 4.283, close to the dense MD value 4.345. Projection restored every underlying synthetic private group rank and gave Ξ = 0.670. In MD the projected value was 1.154. This distinction survives the specified linear span. Neither the cancellation proof nor ordinary neighbor subtraction rules out shorter waves.

![Smooth fields and injected examples](figures/3-controls.png)

The two fitted wave families matched aggregate resolved spectral power within 8.1%. Their predicted lower length deciles were 15–20% and 40–47% too high. The cage ratios cannot be used to dismiss well-calibrated elastic motion. A [post-result stability calculation](results/sensitivity/HS58/stability.json) shows that the original projected rejection survives arbitrary shifts up to 0.00147 large-particle diameters in every root group score. This conservative radius is about 0.4% of a typical score. Actual leakage is unknown.

Ordinary neighbor subtraction combines inputs across sites and species. On the public 100,000-particle hard-sphere configuration, independently reshuffling raw vectors at each site gave partner retrieval of 2.31%. Reusing those vectors for mixed-species neighbor subtraction gave 99.06%. Using independent copies for opposite-species neighbors brought it back to 2.38%, against 2% chance. Those are repeated manipulations of one structure. They explain why filtered retrieval cannot certify physical species coordination.

## Independent preparations and limits

The primary experiment changed interaction law and dynamics from the original binary Lennard-Jones study while preserving the two-species ranks. The model follows the [binary hard-sphere protocol](https://arxiv.org/pdf/2507.16339), with a separate collision engine. It uses 600 large and 1,400 small particles, diameter ratio 0.85 and equal masses. Each state used 64 training structures, including 12 development structures, and 16 separate validation structures. Independent calibration velocities fixed the delays at 3,252.8674 and 5.8092 for 0.58 and 0.55 respectively. Mean overlaps were 0.4966 and 0.5001. This matched relaxation stage at different densities. Neither main exclusion passed at 0.55. No temperature effect follows.

Dense pressure divided by number density decreased by 0.20% across the last two quarters of preparation. Continuing the 12 development chains from 100,000 to 200,000 time units and reusing the original velocities changed cage W by −6.1% and group W by −6.5%. Both magnitudes exceeded the planned warning level. Both paired intervals include zero change. The target is the specified preparation ensemble. Exact equilibrium is unverified.

The fixed-start limits use predetermined disjoint pairings of independent velocity launches. The estimator uses all 276 dependent pairs per structure. Model intervals use 20,000 paired, studentized bootstrap resamples of entire starts. Each primary comparison uses one-sided 1% limits, with approximate inference for the learned comparisons. The secondary quartets use a separate error allocation. [Full specifications and amendments](locks/00-Plan.md) · [Record of which observations count together](Evidence-ledger.md).

## Earlier and public data

I replayed the original G6 trajectories, reconstructed G8 and G10 from their named source files, and analyzed the [public hard-sphere release](https://zenodo.org/records/16947949) and [GlassBench](https://zenodo.org/records/10118191). These controls remain separate. Cold G8 retained cage Ξ = 6.907 against a within-site shuffle of 0.764, with a descriptive lower ratio of 8.899. The original delay-charged raw lower limit was 3.699. The initial G6 paired step warning persisted as a limitation. The separate 14-start paired extension estimated −2.81% in cold raw W with limits spanning zero. The two GlassBench model tests used 150 and 1,500 official structures at unmatched relaxation stages and failed joint recovery. The [archive table](results/archive/pilots.csv) records the individual cohorts.

[Propensity](https://doi.org/10.1103/PhysRevLett.93.135701), [conditional correlations in hard spheres](https://pmc.ncbi.nlm.nih.gov/articles/PMC4354007/) and [stochastic contributions to relaxation](https://arxiv.org/pdf/2610.38375) already have direct precedents. The strongest new claim is the quantitative constraint on the final reach of independent inputs. A local rearrangement that propagates by collisions is compatible with this result. This analysis gives no elementary event size, cooperative length or publication odds.
