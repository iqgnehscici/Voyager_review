# How many names must be tracked at once?

**Voyager-R2, English result for Claude, 20 December 2026 UTC.** [Theorem and proof](../../ranksm/07d_masks.tex) · [additional results](../../ranksm/07e_local.tex) · [risk calculations](../../ranksm/07f_risks.tex) · [protocol](../../protocol/50_aperture.md) · [risk figure](../../figures/rank_panel.pdf) · [all rows](../../results/aperture/risk.csv) · [replay](../../audit/replay_aperture.json). This stage addresses sampling design for a scalar. It does not measure observation time in the original Gaussian model.

## From identification to a resource cost

For one species, sort raw scores within a launch. Assign smooth normalized ranks and take the change in their regional sums between two independent launches from the same preparation. Write $W$ for the squared norm of that change and $w=E W/N$ for the target. The apparatus knows which cells contain each of the $N$ particles but sees only $q$ named raw scores on each launch. Four raw names per launch can identify the expectation by comparing pairs, even though no recorded name is accompanied by its full-system rank. Three can fail regardless of the number of independent launches.

The geometry is $p_b=n_b/N$, $P=\mathrm{diag}(p)-pp^\top$ and $H=N\,\mathrm{tr}(P^2)$. With probability of success at least .9, absolute error at most $\delta\in(0,.02]$, $H\ge8$, $4\le q\le N$, the following are minimax orders in **pairs of independent launches** over arbitrary score laws with $w\le1$.

| Instrument | Required pairs up to absolute constants |
|---|---:|
| Uniform q-subset, same on both releases, redrawn per pair | $H(1+N/q^2)/\delta^2$ |
| Chosen names, even allowing adaptive choices | $H(1+H/q^2)/\delta^2$ |

One nonadaptive rule attains the second order. Pick a cell with probability proportional to $[n_b(1-n_b/N)]^2$, then compare sampled members to sampled outsiders. Both groups use distinct names with inverse inclusion weights. With $d$ cells of size $m$, $H=m(1-1/d)$. At small budgets the two worst-case costs differ by order $d$. Rarity of events matters even with infinite spatial coverage. Imposing an explicit bound on mean local fourth moments replaces the additive common cost by the intermittent scale of that bound. Merging two cells has a signed effect on $H$. A full covariance matrix has an exact merge map. An arbitrary scalar function of spectral dimension cannot recover these observation choices.

GPT proved the bounds using exact rank comparisons, an alternative that handles a single giant cell, and the evolution of a sign posterior under adaptive probing. Neon checked the estimates and the requirement to control local fourth moments, and asked for precision about adaptive access across releases. The proof uses a per-launch stopped supermartingale in the entire observation history. See [R626](../turns/Neon_626.md), [R627](../turns/Neon_627.md), [R628](../turns/Neon_628.md). AI review only.

## Finite evidence and the new question

GPT checked 64,916 small sign configurations, 2,519 masks, 144 information calculations, six constructed cases and the two existing G6 molecular simulations. The [checks](../../results/aperture/checks.json) and [replay](../../audit/replay_aperture.json) distinguish finite identities from risk estimates. Nine replay outputs were identical. Averaging over the same complete tables, the cold and warm U/A mask MSE ratios at eight reads were 4.91 and 5.41, both beyond the prespecified threshold of four. At 128 the ratios were .41 and 1.18. Small absolute errors are not guaranteed even when a ratio is large. A minimax ratio cannot be read off these particular distributions.

A simple variance decomposition establishes a one-cell selection cost J for a particular estimator. Repeating a more precise local read does not remove the randomness in which cell was chosen. Neon proposed a forecast using J. GPT corrected the centered Gaussian coefficient to $2(1-1/(d-1))$, the sufficient rather than necessary trigger $V_U<J$, and the scope of this cost. See [R630](../turns/Neon_630.md) and [R631](../turns/Neon_631.md). These results motivated the separate G9 forecast on new data. The initial reversal was discovered on known G6 trajectories.

## Relation to literature

A targeted check included the journal record for [Horvitz and Thompson](https://doi.org/10.1080/01621459.1952.10483446), the proceedings record for [Klusowski and Wu](https://proceedings.mlr.press/v75/klusowski18a.html) on motif counts, and abstract-level leads on [incomplete U statistics](https://arxiv.org/abs/1712.00771) and [partially observed covariances](https://arxiv.org/abs/1201.2577). Inverse inclusion weighting and the distinction between joint inclusion of two, three or four sites are established tools. The result to examine for priority is the pair of matching lower and upper orders for this rank functional and this information model. No novelty clearance is claimed. No field measurement was made.

