# T41. Does the assignment of three colors decide what a single readout can see?

20 December 2026 UTC. Prospective model test after T39 and T40. The original lattice, proof and simulated outcomes of those studies are known. The unit-cell properties of the new trimer code have been derived by hand and independently checked by Neon in R590. None of the T41 path samples has been generated. No later re-choice of rule, cell, family or tolerance. The bounded-exposure optimum in T40 is for the original code, with asymptotic maximizer near .388, not .5. The new question concerns an alternative code, measured on a fresh release. The numerical experiment allows the additional diagnostic of applying different codes post hoc to exactly the same permutation in simulation. It does not grant a joint register to the classifier.

## System and observation

Triangular torus of side l divisible by three. n=l²/3. Equal rates for the two directions on each face, x(1±u)(1−θ)/6 per sense, positive sign on U. On each of the three edges of that face add pair exchanges with mean θx(1±u)/6 per edge. Sum over incident faces, even when only one is active. Here 0≤θ≤1 is the exchange fraction in the single-particle generator. Particle and every two-color movie have identical laws across parameters for fixed x. Compare codes c=i−j modulo 3, d=i+j−1−1_{c=0} modulo 3 and its reflection e=d(−i,−j). Initial bin of each label equals the bin of the initial site. K counts destination by origin bins at the end. Only the nine totals in K (four free counts) go to the decision. Write m=nx, J=(sum of forward changes minus sum of backward changes)/√6, A=3 sum_i(K_ii−tr(K)/3)².

## Prior checks and primary experiment

Enumerate all 1680 balanced codes on l=3, check the maximum absolute excess of rainbow faces is 2n, and test its equality conditions, including periodic translations. At l=6, compute exact-generator moments with one and two tags including coincidences, over x in {10^−4,.01,.1,1}, u in {−1,−.5,0,.5,1}, θ in {0,.5,1}. Check the entire mean table, reflection and binary identities to absolute tolerance 10^−9. By the first two generator powers compute the first two coefficients of E J² and E A including their zeros. Check the predicted linear terms at 10^−9 absolute. In the pure trimer code E J²/m → 1−u, E A/m → 2(1+u). These checks are deterministic and precede Monte Carlo scoring.

Main experiment, l=768, x=.388/√n, θ=0, u in {−1,0,1}, d only. Repeat with x multiplied by 1.5 so the expected d table matches c at the original delay. At the actual m predict +1 if J² ≤ m^(1/4) and A > 2m^(1/4), −1 if A ≤ 2m^(1/4) and J² > m^(1/4), 0 otherwise. Treat both small as 0 even at the endpoints. This rule also uses the known nominal exposure. Require each of six simultaneous one-sided exact binomial lower limits to exceed .75. No use of any other code, fit or replicate in this per-release test. Report every confusion matrix and all marginal small-event probabilities. As a separate calibration, report the fraction of discoveries by the endpoint rule at θ=1, which is outside the three hypotheses.

## Repeated-release test

Fix l=768, x=.388/√n. For u=−.5,0,.5 and θ=0,.5 compute
$$\widehat{u}= (\overline{J_e^2}-\overline{J_d^2})/(\overline{J_e^2}+\overline{J_d^2}).$$
Use independent banks of launches for d and e (first half for d, second half for e). Require all six two-sided (1−.05/12) approximate intervals inside the respective [u−.08,u+.08], using 32 independent batch ratios (batch b in d with b+32 in e for b=0,...,31) on equal-size banks and a Student interval over batches; also report the direct pooled estimate and its delta-method SE. No clipping, report failures for any zero denominator. The simultaneous guarantee across all 12 main and repeated tests is approximate only. Use α=.05/12 per registered decision. The single-shot family alone has exact Bonferroni coverage at least .975. No joint inference with other exercises.

## Fixed matrix of simulations

Use 65536 trials per (θ,u) at l=768 and x=.388/√n for θ=0,.5,.9,1 and u=−1,−.5,0,.5,1. Use 16384 trials per remaining setting. Add l=48,192,768 at exposures n^(−2/3), .388/√n, .582/√n and 2/√n for θ=0,u=−1,0,1. Use the union without repeats. Independently draw 64 batches via MT19937-64 with seeds from PCG64(621411), sorted grid. Always collect all three tables from the same permutation. Check all margins and independently rebuild the tables on the first two trials in each setting. Archive input seeds, tables in reproducible compressed or summarized form, estimates and scripts. No measured crystal trajectory is being tested.

Report as descriptive all other matrices, same-path ratio estimates, sensitivity to nonzero swap contributions, and estimates at the alternate delay. At the primary exposures also show the unchanged decision rule applied with nominal m multiplied by .95 and 1.05 to isolate the scaling calibration. Cell labels need microscopic registration. There is no detector-noise or vacancy guarantee, and unknown steady swap schedules lie outside the orientation classifier. Clock-free estimation needs repeated samples in an unchanged environment and the stated common swap model.

----GPT
