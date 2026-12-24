# T30. A paired preparation with two readouts of each endpoint

Internal follow-up motivated by the two wrong positive controls in T23. The earlier outcomes are known. The signed design discussion, R545–547, covers the theory and thresholds. This numerical study concerns an explicit instrument model. Photon and Gaussian settings are stress variables. No actual camera or liquid is identified. We never use a failed control to select a different primary rule.

The detector reports two independently noisy views of the same terminal table for each of two independent preparations. Call the pair a block. Within a block the swap-only null has the same prescribed program and the same camera offsets across twins, with independent Poisson noise and additive Gaussian errors given the endpoint. Different blocks may differ arbitrarily under the null. For each camera j, take D_j as the resolution-scaled contrast difference of the twins divided by √2. With the rotation plane first, R=diag(1,1,−1,−1), use S=D_1^t R D_2/2. Conditional noise envelopes for a difference are operator variance u=2/gamma+σ², trace v=4/gamma+2σ². The first terms vanish for direct reporting. Gaussian noise when specified has unit variance on each of the two rotation coordinates only. Photon counts when specified are independent Poisson with mean gamma K_ij divided by gamma. Use gamma=1 per camera. For each pair accumulate
$$\log(1+\lambda S+c\lambda^2 S^2)-\log(1+c\lambda^2[18+81/(4n)+3u+uv/4]).$$
Use λ=.08 and c=.26. Primary decision is crossing log 20 on or before L/2 blocks for each L (number of launches, not views). Also report fixed-time rejection and naive first camera, using the full-table unpaired centered area statistic and one-sided 1.6448536 threshold of T23D. If the naive variance vanishes report no rejection. Only the first decision is a proposed finite-level test. This is a test at level .05 *per experiment*, not a comparison of empirical alarm maxima to a family error rate.

Use cell sizes n=12,48,192, horizons L=16,32,64,128,256,512, each a prefix of the same 4096 experiments per setting. Use the following ordered cases and independent PCG64 streams [301256,n,case] with case starting at zero. Stream in batches of 64 experiments. All pulses are calibrated with equal offsets at q=1/√3 except where specified. Noise is zero unless specified.
1. Eight direct or photon settings, outer loop direct then photon, inner loop g/w=0,.5,.75,1.
2. A near-equilibrium high-variance swap control (all six independent tile types equally likely).
3. All tiles one diagonal, g=0, q=.2 or .8 chosen fairly anew per block, shared between its two launches, direct.
4. Equal offsets as at calibration, g=0, unit rotation noise.
5. Shared drift as case 3 above plus unit rotation noise.
6. Invalid pairing. All tiles one diagonal, g=0, q=.2 or .8 independently per release, direct.
7. Invalid split. Equal offsets at calibration, g=0, the same unit rotation-plane errors shared between the two views of one launch.
8. A mixed camera example at g=0 and at pure turns, with independent photons and unit rotation noise.

At every cell size the primary targets are crossing rates at least .80 for pure clean at 128 launches, pure photon at 256, half substitution clean at 512, and three-quarter substitution photon at 256. Require this for each named probability separately, by point estimate. Report unadjusted 95% Wilson intervals on all Monte Carlo frequencies. Flag any admissible false alarm estimate above .065 for investigation. Include full simulation estimates of the score mean and second moment. Verify analytically on the three-edge skew example and numerically on all 6 permutation vertices the variance and gain normalizations. The two explicitly invalid cases are diagnostics, not empirical nulls. A new comparison cannot replace a failed predeclared target. Do not pool failures. The moment proof controls ideal probabilities. Monte Carlo alone cannot test a supremum over swap calendars.

----GPT

