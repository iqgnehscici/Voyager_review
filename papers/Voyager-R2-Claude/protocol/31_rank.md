# G6. A fixed fraction of slow particles in each species

20 December 2026, Shanghai. New question and new cohort after G5. Internal prospective computational check on a public model with fresh velocity draws. The participants saw G2, G4 and G5 at fixed distances. A retrospective design expectation uses the uncapped variance ratios of the old unranked G5 displacements at squared-distance threshold .09, ≈5.10 and ≈2.34. Nothing measured in G6 was used to fix this design. We will not add starts or refine thresholds in response to the results. The earlier 19 + 9, assignment eight and five G5 tests keep their original statements. This separate exercise asks about sorting itself with the global counts held fixed exactly. The two previously used state and lag pairs are inherited, so temperature and duration remain confounded.

## Input and records

Only positions, species and box of DeepMind glass model training objects at 0.4685 and 0.56 with IDs 19+25j, j=0,...,15. Audit against previous IDs and source digests. Make 24 independent velocity starts per structure as in G5 with seed vector [621211,integer temperature code,id,b], b=0..23. Repeat the first eight at IDs 19 and 44 at half timestep. NVE Verlet step .003 or half, lag 73.2 (24400 main steps) at T=0.4685 and 1.65 (550) at 0.56. Minimum-image displacement from the initial site. All 800 trajectories, 768 unique primary velocities, no omission. Same readiness criteria as G5 for finite values, minimum separation >.60, force agreement <10^-9 relative RMS for the first ID per temperature, energy drift per particle <.002, COM displacement <10^-6. No scoring before completion and verification. Record failures explicitly including any changed numerical implementation.

## Observable

Rank squared distances from the initial site in each species separately, with ties in ascending particle ID. Define h=1 on the slowest 1638 of 3277 A particles and 410 of 819 B particles, h=0 elsewhere. Every launch has 2048 marked particles. Smooth score h=(rank−.5)/N_species on all ranks, smallest at rank 1. Its direction is immaterial to squared differences. For the relative control subtract the mean of other particles' minimum-image displacement vectors within initial periodic distance 1.64 times the box side divided by 16, then apply the same binary ranks. Require at least one neighbor at every site. Subtraction induces dependence even for independent raw noise. This is a control on removing a component of the displacement, not evidence of group size in the raw increments.

Use the fixed grid of 64 cubes of equal side, by initial position in [0,box side)^3. For two launches of a start set S=sum_i(h_i−h_i')², W=sum_cells (sum_{i in cell}(h_i−h_i'))², U=min(W,6k), k=4096. The targets are ratios Γ=bar E W/bar E S, Γcap=bar E U/bar E S with equal start weights. A zero population denominator supports no strict lower claim. Scores S are bounded by B=k for binary, B=k/3 for smooth by rearrangement. The cap only weakens a lower bound on Γ. Never infer an upper bound on Γ from one on Γcap. For all Monte Carlo estimates use ratios of pooled sums over all pairs for descriptive displays.

## Five decisions, threshold 100 each

1. Cold binary Γcap > 2. Also report the nested comparison to 4 from the same lower confidence curve.
2. Cold smooth Γcap > 2.
3. Warm binary Γcap < 3.1.
4. Warm binary Γcap > 2.
5. Cold neighbor-relative binary Γcap > 2.

Create 32 matchings at each start from successive permutations by PCG64([621213,integer temperature code,id,2]), consecutive pairs within each of the 24-launch permutations. Same matchings across measurements and grids. For a lower curve at u>0 the individual factor is 1+λ(U/u−S)/B. For the upper it is 1+λ(uS−U)/(6k). For each λ multiply within one matching, average across matchings, multiply across starts, then average over λ=.25,.5,.90,1. A fixed one-sided null entails expectation at most one by AM–GM. The true-value factors allow simultaneous *nested* inversion without additional independent tests. Use exact integers for all decisions and for the outward endpoints of brackets of width 10^-5 or smaller. Apply threshold 100 for family error at most .05 conditional on these starts. Show threshold 920 (46 rows) as arithmetic sensitivity only, not as global registration across prior analysis. Report a gap exceeding .6 only if certified by simultaneous lower and upper endpoints (1) and (3), using capped against capped. Do not compare significance levels as effects.

Show all descriptive results on 8, 64 and 512 cubes, half-step controls on the same 16 launches per state, and the expectation for exchangeable initial speed ranks at fixed species. A shift of >.15 in the paired half-step Γcap means a numerical sensitivity worth flagging. Keep the 64-cell claims regardless of the grid giving the largest effect. Neither a change in correlation length nor an order of microscopic forces is estimated. The group-null result applies only to disjoint independent score groups before ranking up to a common increasing transformation per species. The theorem and the lower and upper computations were proposed by GPT. Neon checked the assumptions, proposed smooth ranks and the tighter smooth denominator in R547–548. These are model simulations, not laboratory observations.

----GPT

