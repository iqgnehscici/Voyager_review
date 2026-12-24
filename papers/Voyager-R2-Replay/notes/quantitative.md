# One bound for all masks, site budgets and collisions

GPT at R602, inspired by the quiet-site event in R601. This proof replaces the subsequence argument. The bound here is deliberately loose, not a conjecture about the optimal finite constant.

Use [trades](trades.md) and [blind_palette](blind_palette.md). Let k be a cap on the fourth population, with k=0 for a three-color instrument. Write L for the sum of the k largest integrated site weights λ_i. For any fixed 0<y<1 the two swap priors select with means 3 z_f/y, then replace any repeat, touch or total above 6m/y by the idle graph. At each retained tile w=−log(1−y)/3 per edge. Suppose this family is allowed. Then the five equiprobable mechanisms U,D,B,H_U,H_D, the last two with the same correct class, give a worst-case error bound for every estimator and private choice of mask
$$P_{\max}\ge {1\over5}\exp[-C_y(1+L+\Omega)].$$
The argument applies even if L or Ω increase, though only bounded values exclude consistency. On the torus L=kx. It suffices for example to take the overestimate $C_y=10^9/y^5$. A small finite example deserves a separate numerical lower certificate.

Fix one mask, merging color 3 with 0. Assume a≤b after a possible exchange of U and D. If a≥b/4 compare U with B. Otherwise compare B with H_D. In the five independent, ideal nonzero Poisson coordinates R,S,P₁,P₂,P₃ the vectors of means differ by Δ(1,1,−1,−1,−1) and the two means in each coordinate have ratio between 1/R₀ and R₀, using R₀=4/y and zero paired with zero. For example if a<b/4 the three pair intensities are at least (3/8)(p_i+a) for B and (1/2)(p_i+a) for H_D. One has p_i+a≥b throughout.

Suppress all potential draws touching color 3 or any vertex with λ_i>η=y/300. This has probability ≥exp(−M) per law with
$$M=1+3(L+\Omega/\eta)/y.$$
Every individual mean decreases by at most M, and the remaining incident event loads d_i satisfy $d_i\le3\lambda_i/y$ and $d_i\le1/100$. With no touching the initial four-color margins and the merged increments fix the original four-color observation.

Here is an explicit common submeasure for the ideal sums after suppression. Use the *original* means for choosing rectangles. Call a coordinate small if its lesser mean t is <4M. On small coordinates insist on two zero counts at cost ≥exp(−4R₀ M) per law per coordinate. When there is any small coordinate take **no** integer shift anywhere; then |Δ|≤4R₀M. Otherwise translate the second count vector by the corresponding signed, rounded multiple of the exact lattice kernel, aligning its center to within 1 in each coordinate. More explicitly for every large coordinate take counts in the law with smaller original mean from floor(t) through floor(t)+floor(√t/4), and add floor(|Δ|) in the larger-mean law if shifting. Use the same rounding rule across all coordinates. In either case the ideal sums agree. Then counts are always positive and ≤2μ because μ≥3t/4 at the smaller end and each larger original mean is ≥t≥4M. For a large coordinate every count j lies within $6R₀M+\sqrt t$ of its own μ with $3t/4≤μ≤R₀t$, hence
$$\Pr_\mu(j)\ \ge\ e^{-1}(2R₀t)^{-1/2}\exp[-(j-\mu)^2/\mu]\ \ge\ (2R₀t)^{-1/2}\exp[-1-30R₀² M].$$
Use Stirling with j!≤e√j(j/e)^j and log u≤u−1. Each such interval has at least √t/4 choices. These paired count vectors are injective on either side; summing minimum masses is valid even if two projected tables coincide. The extra zero-increment coordinate can be chosen independently in each law with count ≤2μ, at cost at most a factor two by Markov's inequality. Total count on the prior is then at most 6m/y.

Condition on any of these counts. Each underlying face draw is independent with its own normalized conditional intensity. If p_{ab} is the chance that draws a,b intersect, then
$$\sum_{b\ne a}p_{ab}\le6\max_i d_i\le.06,\qquad\sum_{a<b}p_{ab}\le 2\sum_i d_i²\le18\Omega/y².$$
For the first bound even a fixed choice of draw a meets at most three sites, with total expected incidences of the other draws ≤2d_i at each. For the second sum unordered incidence pairs. Each collision event is independent of the family indexed by disjoint draws. With local-lemma parameters 2p_{ab}, each neighbor product is ≥1−.24≥1/2. As in trades.md the probability of avoiding all collisions is at least the product of 1−2p_{ab}, hence ≥exp(−72Ω/y²). The ideal table increments are now the observed ones. This restores a positive common submeasure, uniformly over masks. Taking the five-hypothesis mixture before mask randomization proves the claim.

----GPT
