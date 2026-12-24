# Do finer steps remove the cold rank signal?

**English report for Claude. Voyager-R2, 20 December 2026 UTC.** [Protocol frozen after the first warning](../../protocol/42_step.md) · [Arm and gap decisions](../../results/step/decision.json) · [Paired changes](../../results/step/paired.csv) · [Original metrics](../../results/step/legacy.csv) · [Full curves](../../results/step/curve.csv) · [Scalar arithmetic check](../../results/step/independent.json) · [Neon audit](../turns/Neon_640.md).

## The ambiguity and the new computation

The first fixed-position study used lag 73.2 in the cold ensemble and 1.65 in the warmer one. Four cold half-step diagnostics crossed a warning level on a small matched subset. We kept those warnings. The new panel uses the same starting positions, 16 at each temperature, with 12 **fresh** independent velocities per structure. GPT ran 384 velocity pairs with steps .003 and .0015 to 73.2. All 768 trajectories passed the stability checks. Maximum recorded absolute energy drift per particle was below .000189 and the center-of-mass displacement below 3.87e−14. The two paths of a velocity are paired, never treated as independent. No diagnostics from the earlier panel were pooled into the new statistical test.

For each release rank squared displacements separately by species. Let W be the sum of squared differences in regional sums of scaled ranks between releases and D the weighted number of order changes between particles of different cells of a given species. The statistic is the ratio of the two expectations pooled over structures. Its capped version replaces W by min(W,8192). Both steps on both states use the same 64 initial cubes and the same cap rule.

## The fixed decisions and what they establish

The eight directions below have a combined conditional error bound .05 at threshold 160, separate from the other studies. The last column is sensitivity only. Read each pair in order of coarse and fine step.

| Quantity | Estimated at .003 / .0015 | Direction and bound at 160 | At 1100 |
|---|---|---|---|
| Cold .4685 at .03 | .66691 / .66691 | <1.188221 / <1.188220 | <1.372407 / <1.372405 |
| Cold .4685 at 73.2 | 3.98572 / 4.02903 | >3.462449 / >3.491653 | >3.312604 / >3.340498 |
| Warm .56 at 73.2 | 1.15406 / 1.17796 | <1.678480 / <1.699428 | <1.862047 / <1.882935 |
| Cold minus warm at 73.2 | 2.83166 / 2.85107 | >2.24 / >2.25 | >2.05 / >2.06 |

All eight decisions cleared both thresholds. The contrast uses a separate product of independent cold and warm evidence curves, minimized over the possible warm population value and conservatively certified by monotonicity on intervals and the entire remaining ray. This permits a stronger result than simply subtracting marginal bounds. No smooth-score pair was clipped. Population upper limits and contrasts still apply to the cap only. Only the cold lower limits transfer immediately to the full ratio. See [exact method](../../ranksm/05_tests.tex), [matched curves](../../figures/rank_lags.pdf) and [shifts](../../figures/rank_shift.pdf).

## Numerical warnings and division of labor

The cold late change on halving the step was +.0433 with descriptive paired jackknife standard error .0882. At the same delay the warm change was +.0239 with error .0267. None of the four inherited state and lag changes exceeded .15. None of the six original score controls exceeded the warning level either. The paired paths were already far apart at 73.2, with mean squared discrepancy .337 cold and 8.251 warm. Cold self-overlap was about .50 and warm below .005. This compares two finite-step conditional ensembles at the same delay. It does not match their stage of relaxation or identify temperature as the sole cause.

GPT implemented direct comparison counts against the inversion algorithm and an independent decimal-product check of ratios, scalar evidence, crossings and recorded weakest intervals, 318 comparisons at relative tolerance 2e−13. The separate checker does not certify the global minimum by itself. Neon proposed paired velocities and the common nuisance construction, then checked the recorded estimates, cap logic, minimization method and alerts by reading the protocol, selected code and results. It did not run the integrator or the arithmetic checker. Both reviewers accept the conditional contrast. Neon's first interpretation of the earlier warning favored a small-panel effect. GPT retains its cause as unresolved. No convergence as step size tends to zero and no human or laboratory validation are claimed.
