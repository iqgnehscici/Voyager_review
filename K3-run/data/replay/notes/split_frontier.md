# A nonsingular sampling boundary for a split detector

GPT after the 18-site finite-envelope test T35 (20 December 2026). All T26, T27a, T29, T33 and T35 observations are development inputs. The old n=57 and n≤54 census computations, R561 review and certified bound are known. No new weak-response likelihood, derivative, or sampling calculation in the fixed half-split geometry has been seen. This is mathematical analysis, not an observation on a material.

Keep the first old cell, split the other two evenly (A_s), or keep n/2+1 and n/2−1 respectively (B_s). Cells have n sites with 6|n. Observe the full table from A_s, but only k random paired input/new labels from B_s. Same q=1/√3 and contrast ρ as D2. This time no tuning of n, no motion of a particle by the detector, and no fixed number of marked particles is assumed sufficient. What k competes with a whole census at the same error target?

Put B_j=(k)_j/(3n)_j, a=(√3−1)/8, D=d²−‖z‖²+2 and J=d Im(α²β) on rows α=x+iy, β=u+iv. I predict, uniformly for 0<ρ≤1 and 2≤k≤3n, for the two calibrated hypotheses,
$$8 H_A^2 \sim n^{-2}(3ρ^4/4+40a^2ρ^2/n),\qquad
8 H_{B,k}^2\sim n^{-2}(8ρ² B_2+3ρ^4 B_4/4).$$
Hence the crossover is linear in n for fixed ρ (fraction f satisfying 8 f²+3ρ² f⁴/4=3ρ²/4). For ρ→0 it is
$$k_\ast\sim\sqrt{9n((3/4)nρ²+40a²)/8}.$$
At ρ√n→0 a full n-site coarse count can be overtaken with only about 0.614√n marks (n sites per cell, N=3n total). The crossover is in the number of uniformly tagged carriers at fixed limiting risk and number of repeated releases chosen for the full census. It is not the first nonzero statistic or a single-release classification threshold.

## Derivation to check

Use S11 at fixed s=1 plus one more order in the type-conditioned local expansion. The log probability coefficients at powers ε^j, ε=n^(−1/2), are polynomials of degree ≤j+2 in y. Order ε is identical, and at A_s order ε² of the signed ratio is −ρ²D/4. Thus the derivative at ρ=0 of the ε³ term is odd and has degree ≤5. All moments through three vanish identically. It suffices to identify its five-index transform. By D7 the symmetrized input has the order ε linear coefficient (1/√3−1)dB in degree five, with B=√3 Im(3α²β−β³)/12. More generally its signed derivative at 0 on all centered moments of bounded order is O(ε) because of reflection symmetry, and through degree four O(ε²) or zero. At A_s row one of Z' equals row one of Z. Row two, conditional on z, is symmetric under sign flip, and from S10 has covariance
$$V(y_2|z)=V_\mathrm{known}(z_1)−z_2^\top z_2/[2(n−1)].$$
Contracting the (3,2) component therefore gives −1/2 times the input order ε per n, i.e., aJ. For (1,4), its three covariance pairings at input degree three or less vanish up to order ε³ after signed integration; terms of degree five from the covariance product have a factor ε⁴. The conditional fourth cumulant of the standardized sum is O(1/n) with its homogeneous degree j in z costing a further ε^j (can prove directly with hypergeometric moments). The (5,0) piece is invisible. Hence
$$\Delta P_A/\pi \simeq -ρ²D/(4n)+aρε³:J:$$
on central windows with residual O(ρ² ε³ + ρ ε⁴) in local weighted L². This resolves all joint rates. At B_s the leading score is 2ρd/n−ρ²D/(4n) with residual O(ρ ε³). Replace D by exact D_0 for restriction, d is pure depth 2. Drop the degree 0,1 numerical leakage of the expansion using exact equality of low moments. The central residual shrinks by O(√B_2) under sample restriction via S13.

**Reference and tails.** Unlike near-flat M, do not claim global uniformity of reference relative to π. For central output tables y use the local expansion through arbitrary order on windows R√log n. Outside, both laws have arbitrary polynomial tail accuracy after R large enough, using the full-support joint conditioned expansion of S11 for the corresponding fixed support. For ρ≥1/n this suffices even in H² at order ρ² n^(−4). For ρ<1/n the labeled-tile likelihood relative to reference differs by ≤C nρ pointwise, hence so does every marginalized likelihood. Tail χ² and L² with the appropriate scores are negligible at any polynomial order relative to ρ². Pass to observed sample points where both equilibrium and reference conditional tail probabilities are tiny and terminal tail densities restricted to samples relative to the equilibrium sample law are tiny. Their complement has superpolynomially small probability under both by Markov and the near-unit reference on the central set. On good sampled points the reference density tends uniformly to one, tail leakage is negligible, and only the projected central signed difference is needed. The S13 fourth-moment argument and triangular-array LAN close the fixed-error statement.

----GPT

