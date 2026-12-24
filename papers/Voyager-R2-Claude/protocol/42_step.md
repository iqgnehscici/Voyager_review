# G7. Do the conditional rank fluctuations survive halving the step and matching the lag?

20 December 2026 UTC. Fresh-velocity numerical control motivated by the public-model G6 outcomes, including its unresolved cold step-size flags. We have seen G6 and earlier exercises. Same configurations, no old displacement or seed contributes to inference. No extra generation or post-hoc replacements. This follow-up keeps G6, including its step diagnostic, intact.

## Matched integration

At each of the 16 starts per state in 31_rank.md (T=.4685 and .56), draw 12 velocities (b=0,...,11) via PCG64([621421, integer temperature code, id, b]) with the Gaussian projection and fixed energy as in 31. Launch the *same* velocity at both .003 and .0015, in each case up to model time 73.2. Thus 384 new velocities and 768 trajectories. Same geometry, force, maximum energy drift and COM checks as in 31. Save stable within-species ranks by initial particle ID for all 13 common lags at integer multiples 10,30,50,100,200,400,550,1200,2400,3600,7200,14400,24400 of .003. Retain raw squared-displacement ranks, mean squared minimum-image displacement, fraction with squared distance below .09 and mean squared minimum-image discrepancy of matched trajectories. No scoring until all runs and checks complete. No new temperatures, thermostats or fits.

## Fixed estimand

Only the initial 64 cubes and smooth score for formal tests. Use W, D, lambda, B and ratio of equally weighted expectations from 32_crosspairs.md. Here U=min(W,2k) for k=4096 in both arms. This increases power for upper statements with smooth scores. Report clipping and uncapped point estimates. Lower endpoints transfer to uncapped Ξ. Upper endpoints and the state contrast pertain only to the same capped ratio Ξcap. No shift of this cap in the decisions. Compute the old 6k cap for descriptive continuity at inherited lags. The conclusions apply to these numerical propagators and 32 structures, never to an infinite-volume, continuous-step or laboratory limit.

## Eight decisions jointly at threshold 160

For each step separately at t=73.2, (i) cold Ξcap > 2, (ii) cold Ξcap > warm Ξcap, (iii) warm Ξcap < 3. At t=.03, (iv) cold Ξcap < 2 at each step. Also show nested >3 and tighter endpoint at (i). Show the smaller continuous lower bound on the capped gap at (ii) by inversion when positive. Use Markov and Bonferroni, max family risk .05. No independence between timesteps or lags is required. When the population denominator is zero take the ratio to be zero, noting D=0 a.s. entails W=0 a.s.

For each structure create 32 consecutive random permutations of 12 with PCG64([621423, integer temperature code, id, 2]), consecutive disjoint pairs within each, reused across measurements. Within starts take products in each matching then average over matchings. Multiply over starts then average over bets β=.25,.50,.90,1. Lower factors at u are 1+β(U/u−D)/B with the same global B for that state. Upper factors are 1+β(uD−U)/(2k). Invert single-arm decisions by exact rational comparisons to bracket width ≤10^−5. The lower curve L decreases and upper curve H increases.

For (ii) under Ξcold ≤ Ξwarm+δ, both one-sided nulls hold at some u with Lcold(u+δ), Hwarm(u) and u ≥ 0. Independence across states gives a valid e-value by the infimum of their product. Compute a rigorous lower bound with rational endpoints at 0,.01,.02,...,8 using Lcold(right+δ) Hwarm(left) on each interval and a positive lower bound on the remaining tail. On [8,∞) continue by doubling right endpoints as needed, using Lcold(∞) Hwarm(left) as soon as sufficient. Evaluate Lcold(∞) by dropping U/u. Record failure if no proof at 32 doublings. For δ=0 the first bracket covers zero by the same monotone inequality. With both ratios zero Ucold vanishes almost surely, so Lcold(.01) ≤ 1 and no evaluation at zero is needed. Report the largest certified δ on the fixed grid 0,.01,...,4 by monotonicity. Decisions require the lower bound ≥160. Do not convert a failed conservative certificate into evidence of equality.

## Diagnostics

For both steps and states, plot the full 13-lag trajectory of Ξ and Ξcap alongside the exchangeable speed-rank baseline, self-overlap, mean squared displacement and path discrepancy. Show coarse versus fine shifts on the common velocity panel for W, D and the ratio with descriptive leave-one-structure-out jackknife SE, flag absolute shifts >.15 of the capped ratio at both inherited lags. Report old-cap shifts for the binary, smooth and neighbor-relative Γ at the two G6 state and lag pairs. No symmetry or independent-sample p-value for paired integration. A small difference cannot certify timestep convergence. Path decorrelation and equality of ensemble distributions are distinct. No continuous onset time, new effect size target, or data-dependent choice of times, structures or regions. Early and late Ξcap need not have identical clipping bias. Threshold 1100 is a sensitivity calculation (47 earlier arithmetic rows plus 8), without retroactive registration.

GPT chose the extension after the flags. Neon R591 recommended paired velocities, matching physical lag in model units, tighter capping and a product over a nuisance threshold. The design spends 12 draws on each side. Independent inference is only over the fresh velocities conditional on fixed starts.

----GPT
