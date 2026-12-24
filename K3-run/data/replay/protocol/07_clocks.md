# G3. Can local relaxation be ordered by one sample-wide clock?

Decision of rounds 428–429. This additional family is frozen during G2 trajectory generation, after G1 reduction and before we computed, inspected or selected any scientific G1 or G2 outcome. The available checks concern starting geometry, archive grids, solver quality, energies, IDs and duplicate launches. No change to 06 or its families. Local timestamp and hashes only. Here G3 names an analysis. Numeric input group 3 in the files always denotes the half-step check.

## Question and units

Data, sensors and integrity requirements as in 06. Three tests of the all-particle independent G2 cohort at T=.50, t=10.8, 16 configurations, 24 launch replicas per configuration. Assume independent launches and independent latent conditions across replicas conditional on the starts. At every starting configuration allow an arbitrary latent state U per launch. Conditional on U assume each block return count has variance at most the sum of individual Bernoulli variances and twice the expected number of reciprocal hits within that block. Independent transposition dynamics with conditional independent readout through a common destination response imply this bound. It is sufficient and the tests are conditional on it. Additional assumptions differ by test.

For d=2,4,8, use nested equal cubic subdivisions of the original [0,L)^3 torus into d^3 cells with origin zero and axes as stored. Particle memberships come only from the initial configuration. Sum over non-empty cells. No choosing a rotation or origin from responses.

## 1. Ordered conditional means

The vectors of conditional cell means at each tested resolution are almost surely totally ordered componentwise within each start. No smoothness, rate, linearity, strict monotonicity or common function across cells or starts required. Pair launches without replacement. With Δ_i=h_i−h'_i and D_b the cell sum of Δ, set
$$D=\min(\sum_b (D_b^+)^2,\sum_b (D_b^-)^2),\quad B=\sum_i\Delta_i^2+2(c_2+c'_2).$$
Use all reciprocal pairs for B. The factor is 1+λ(D−B)/(2k) at k=4096. Use 32 random perfect matchings for each start, PCG64([620431,int(T code),ID,2]), using successive permutations reshaped row-major. Use the same matchings for all d and λ. Each difference of latent means lies in one of the two orthants, so E D≤E B and B≤2k.

## 2–3. Low-dimensional affine response

Separately test covariance of conditional cell means having rank at most r, r=1,2. This is a linear model constraint. A nonlinear one-clock system need not have rank one. Divide launches into independent groups of m=6,12,24. For each group use the unbiased covariance matrix S of cell return counts over launches. Set
$$T_r=\{\operatorname{tr}S-\sum_{i=1}^r\lambda_i^\downarrow(S)-\sum_i\hat{\mathrm{Var}}h_i-2\bar c_{2,\mathrm{in}}\}/k.$$
Count only within-cell reciprocal pairs here. Factor 1+λ(m−1)T_r/m. The spectral tail is concave and downward biased. Each nonnegative factor has expectation at most one under its own null. For m=6,12 use 32 random groups of partitions (32 permutations with disjoint groups within each permutation), PCG64([620431,int(T code),ID,m]), same across tests and scales. m=24 needs just one grouping.

## Combination and interpretation

Multiply factors across disjoint pairs or groups. Average the 32 products within each start. Multiply across starts at common settings. Average these products with equal weights across d, λ=.25,.5,.9,1 and, for tests 2–3, m. Each of the three tests requires e≥60 at family level .05. Also report the conservative simultaneous screen e≥140 over all seven tests from 06 and 07. Do not select a successful subtest or identify a scale using a mixture rejection. As a stringent single-scale check require an individual d mixture e≥180 (nine per-scale tests). For a claimed intermediate-scale effect also require a positive paired gap at that d on the weighted version below with lower end of the 95% start-bootstrap interval above zero. The latter is descriptive, not an additional calibrated test.

For interpretation average D and B over all distinct pairs and show D−B per 2k. Also divide each squared contribution by its own cell occupancy, each Δ_i² and each incident mutual hit by its site's occupancy. Use the total incident charge, including cross-cell hits. Include singleton and one-cell endpoints. Plot mean weighted D and B, their difference and the plug-in (sqrt(mean D)−sqrt(mean B))_+² lower-bound functional. It is a population lower bound on latent squared discordance under the conditional noise assumption. Plug-in values are not lower confidence limits. Both weighted terms decrease under cell mergers. The gap is nonpositive at either endpoint by construction, so positivity somewhere diagnoses failure of the joint model without proving a preferred intrinsic length. Include full-group rank tails at d=2,4,8. Report G1 and other G2 conditions descriptively at the final stored delay, earlier lags and radius/COM controls as available. Use 06 start bootstrap for descriptive summaries. No mechanistic inference of a particular type of event or proof of multiple physical clocks from rejection alone.
