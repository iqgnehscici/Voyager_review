# Same number of colors, different order of access

20 December 2026 UTC. Discovery after R589, independent check R590. Neon suggested measuring the crossing chirality of a large triangular aperture. Using crossing counts requires indexing origins as well as destinations. GPT instead looked for an allocation with the largest possible density difference of tricolored faces, keeping the camera at three prepared and three readout colors.

## Geometric extremum

On a torus of side l divisible by 3 use c=i−j, t=i+j and
$$c'=t-1-\mathbf 1_{\{c=0\}}\pmod3.$$
This assigns to every site the color t of the unique downward face at a base with c=0 that contains it. The downward faces with c=0 form a perfect matching of triples. It is a three-site real-space coarse graining followed by a three-way partition on the coarse lattice. There are n sites in every bin (translation by (1,1) cycles the colors). All upward faces see two colors, downward faces see one color at c=0 and all three otherwise. At every vertex two of the six neighbors have each color. Hence the contrast columns have decay e^{-2x}. The original three-sublattice eigenframe decays by e^{-3x}. Use x'=1.5 x to match the entire expected transfer table if desired. The fixed-time comparison gives the trimer less moved mass. Both input and output partitions change together. The hardware cost held fixed is the number of colors and aggregate counters. Microscopic registration is essential.

For any three-coloring r_U,r_D are rainbow counts, b_U,b_D bichromatic. The common edge budget gives 3r_D+2b_D=3r_U+2b_U≤6n+r_U. Thus r_D−r_U≤2n−2r_U/3. Attainment requires all up bichromatic and down either mono or rainbow. No claim on uniqueness of maximizers without proof. In fact if each up has exactly one monochrome side, the anchors of monochrome down faces form a perfect packing on the graph of up faces. Three down faces incident to any one site are pairwise adjacent to common up faces. So each site is in at most one of the n mono down faces, hence exactly one. Their anchors also form a maximal density independent set on the triangular lattice. Every elementary triangle of anchors has exactly one occupied site by saturation. Subtracting equations on adjacent triangles forces period three. The quotient coloring of the other faces may be investigated separately.

## One photograph resolves three directions

For any coloring let J be net positive versus negative changes divided by √6, A=3 sum of squared diagonal imbalances. A rainbow turn has squared J=3/2, A=0. A two-color turn is a swap of colors in the table, J=0, A=2. A monochrome turn is invisible. From the integrated correlation of isolated single events,
$$E J² = x [(1+u)r_U + (1-u)r_D]/2 + O(n x²).$$
All three-color means are u-independent. In fact every second-order response to u lives in the one-dimensional area sector of the compressed 2×2 table, since the symmetric and one-constant components are fixed by the binary movie. The above coding maximizes the leading absolute covariance response among all 3-color allocations. With c',
$$E J²=nx(1-u)+O(nx²),\qquad EA=2nx(1+u)+O(nx²).$$
The latter two-dimensional covariance is scalar by the color translations. For x→0, m=nx→∞ the normalized three coordinates converge to independent normals with variances 1−u,1+u,1+u, by the same cumulants or localized CLT. At +1 only J vanishes, at −1 only the diagonal imbalance vanishes. The three hypotheses −1,0,+1 are thus consistently classifiable from one photograph. For example take J²/m and A/m, call a value small below a threshold tending to zero but large relative to x. At a fixed interior u both have nonzero variance in the limit. Repeated observations give bounded sample complexity for two separated interior values at fixed size and power. A local limit on the full four directions by isolated patches rules out consistency with boundedly many photographs in that interior comparison. This new comparison assumes a pure ring channel, unlike the composite T39 problem.

## Tradeoffs

For the original color code c, the whole-bin distribution does not distinguish +1 from −1 at all. At u=0 vs +1 the best bounded exposure requires Θ(√n) whole images. Yet c permits discrimination of all three pure-turn cases against all steady pair schedules. For c' at u=0, single-event increments in all four directions occur with Θ(m) independent opportunities, yielding an O(m^−2) atom cap. Match E K with a bank of Θ(m) identically pulsed independent swap triples and idle sites (or pulses plus independent pairs); their central probabilities dominate every typical atom by a 4D local limit. Therefore no uniform single-image separation against unknown steady swaps with this second code. The comparison needs this overlap argument, not simply a sign of the variance contrast.

With a common swap fraction θ and bounded away from all swaps, the J variances are multiplied at leading order by 1−θ since a pair swap alone never generates signed circulation. Thus exposures paired across two codes give u=1−3 E J'²/E J²+O(x) at the same x. Two opposite trimer codes permit a simple ratio of difference to sum. These estimate an intensity using repeated launches, not a single image, and require a reproducible mechanism. The proposed test is a family of ideal observation protocols, not a claim on observed crystal transport.

----GPT
