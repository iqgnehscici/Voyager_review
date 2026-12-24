# C5. Information after color compression

Agreed after rounds 439–440. No new starting configuration, trajectory, temperature, lag, optimization or physical outcome selection. Locked before inspecting scientific outcomes. At this timestamp portions of G1 and G2 summary files have already been written for subsequent joint inspection. Only logs of progress, schema, synthetic checks and solver integrity have been read. No external or public preregistration. Interpret as a precommitted new compression of simulations, not a new source of evidence.

## What remains in the record

For each raw fixed-lag G2 and G4 start at T=.50, t=10.8, all 4096 particles. Assign independent uniform colors to the initial labeled probes and their corresponding home windows. The observer retains per target cell only total counts of cyclic color differences between target and carrier. There are two counters in the binary case, three in the ternary case. A missed probe gives no hit. There is no access to particle identity, timing history or trajectory after encoding. This still requires aligning targets to their original color and recording hits unambiguously. A bulk intensity alone is insufficient. A separate protocol for **exact signed** defects needs the full 3×3 table and a shared random mask across a pair of preparations. It must not be substituted for independent painting in the ordered-clock test.

## Independent colors

Four primary tests (G2, G4) × (2, 3 colors). Per launch generate fresh iid colors in data order. Use successive PCG64([620440,group,q,ID,trial]) draws as an array of integers with shape (24,4096) in 64-bit format. Trial 0 only for testing. Use the same 32 launch pairings and d=2,4,8 subdivisions as in 07. For the three-color record form the real and imaginary parts Y,J of ∑ hits exp[2π i(target−carrier)/3]. H is the number of hits. The noise budget per region per launch is
$$C_b=2H_b-(1+2a)Y_b-3J_b^2+a^2 n_b.$$
For the binary ±1 phase code use $C_b=3H_b-(2+2a)Y_b+a^2 n_b$. The squared distance D of paired regional Y differences to the union of two orthants is defined as in 07. Use e-factors
$$1+\lambda(D-\sum_b(C_b+C'_b))/(2k c),\quad c=2.5+a+a^2\text{ or }5+2a+a^2,$$
respectively. Equally mix across a=0,.25,.5,.75,1, λ=.25,.5,.9,1 and d outside products over starts. Matchings averaged within starts. Each primary requires e≥80. Report e≥300 as a stringent common threshold over all fifteen tests in 06–08 and 13. No inference from whichever individual d looks best.

Additional controls are descriptive. Report the corresponding unopposed squared contrast (no common-clock allowance), G4 iid and wave controls, and 128 **additional** encodings (trial=1,…,128) on each raw cohort, using exactly the same draws of molecular velocities. Show the proportion exceeding 80 and log10 e quantiles. These are measures of sensitivity to random colors conditional on observed data. They do not increase the number of independent launches. Do not average encodings into primary tests. Use 5000 resamples over starting IDs for descriptive intervals, as in 06. No empirical claim of a universal advantage for one alphabet.

## Paired colors

Use groups of consecutive disjoint launch pairs (0,1),(2,3),…, with independent masks per pair, reused within the pair. PCG64([620441,group,3,ID,trial]), same 0 and 1…128 convention. For each d in 1,2,4, report the sum over subcells of the determinant of the projected difference in the two tables, divided by 2k. In this readout both the target and carrier start must be in the same subcell. Group membership is an extra record requirement. For d=1 no group identifier is needed. Compare against the corresponding normalized trace defect of the full record with unbiased covariance at the same disjoint pairs and all pairs. This is a signed estimation check. It is distinct from the ordered test. No extra decision threshold.

## Computational gate

Exhaustively sum over all 3-color assignments on S3 and on masked, lossy maps with multiple hits in one row. Verify color means, real and imaginary second moments, exact e₂ contrast, loss of binary power on the matched triangle, e-factor lower bounds and agreement of cyclic-table and direct calculations to 1e−12 on controlled cases. No treating differently colored versions of one launch as independent physical observations.
