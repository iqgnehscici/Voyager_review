# A sharp local clock condition for the fourth color

20 December UTC. GPT after proposing the four-class problem. Same torus, 4 mutually exclusive decisions, deterministic coding, 1 launch and same bins both sides. The ordinary steady Poisson swaps may be confined to the original nearest-neighbor triangular edges. Let r_n be a known upper envelope on the total *integrated* swap rate incident to each site. This is an expected number of attempts, not a bound on the jump count. Suppose r_n≥2x so the matched pair model is included. Take m=nx→∞, nx²=O(1).

**New conclusion.** Three colors are necessary and sufficient if r_n→0. Four are necessary and sufficient for vanishing maximum error otherwise (four needed along a nonvanishing subsequence). This is not about a physical jump rate becoming large in absolute units. On a shrinking measurement window, a fixed bound on rates in units of the tracer clock is in the *three*-color regime. The fourth color protects against unresolved fast sites. No lower bound here against a secret random mask chosen after the rates. A calibration of the entire single-tag generator gives the weak-profile promise.

## Necessity for the fast null, even on local contacts

In the third case of four.md, the bounded-rate steady surrogate can use *physical nearest-neighbor exchanges*. Along a subsequence r_n≥δ>0 allocate disjoint elementary rainbow faces out of the D rainbow bank. Need O_δ(b) versus Θ(b/x) available, where b=x r_D/3. Use triple pulses of integrated rate δ/4 on each of the three edges. Their lattice span is unchanged for every fixed δ>0. Then supply each color-pair reservoir by disjoint nearest-neighbor edges of rate δ/4. For color pair i the number of available edges is E_i with x E_i/3=p_i+a. Need O_δ(x E_i) of them, the largest term required by any one bin pairing. Taking the smallest edge bank first, excluding the already used vertices, works by degree six. The triples consumed O_δ(b) faces, b≤p_i+a. All of this fits the site-rate envelope. An asserted connectedness requirement can be met in a limit by turning on the remaining edges at arbitrarily tiny rates, within slack. Even when rates must be strictly positive, their sum can be made o(1).

## Three colors suffice when every site is slow in integrated time

Let r_n→0. Write f∈(0,1) for the fraction of the torus in a square of the *original* sublattice c, with the complementary bulk using the trimer d. Take f→0, f≫r_n and fm→∞, for instance f≈max(√r_n,m^−1/2). Round the side down to a multiple of three. All bins have the same population n. The interface sees O(x√(nf))=O(√f) pulses on average. In the bulk the trimer's U turns have zero single-event J, while D turns give zero single-event A. Thus for the three pure models the squared-amplitude orders are

| model | J² | A |
|---|---:|---:|
| U | fm | m |
| B | m | m |
| D | m | O_p(1) |

All displayed leading orders, after division by the indicated scales, converge to positive multiples of χ² laws. The contributor to J in U is the small original domain alone, with leading variance 3fm. Trimer area in U and B comes from all three pair directions. Boundary and collisions cost O_p(1) in the underlying unsquared coordinates. The means of centered diagonal changes from the nominal full cells vanish, with at most O(x√(nf)) caused by interfaces. The joint conclusion needs only marginal CLTs.

To reject S with probability approaching one, add a lower threshold on J² much smaller than fm but larger than r_n m, along with a gate c m ≤ D ≤ C m, for example m ≤ D ≤ 10m. Then resolve the two nested J levels, and distinguish D from B by a diverging threshold o(m) on A. No null variance floor on A is required.

For the proof let W be the sum of integrated exchange rates on unlike-color edges and r the largest site load. Isolated edges give ED≥2W exp(−2r) and D≤2×(number of unlike-edge firings) by tracking bin transfers. Var D=O(ED) by linear martingales. E J=0 by steady rates. Apply Poisson Poincaré by inserting a swap at time s on ij. Only two labels change endpoints, so the squared difference is bounded. When the edge is unlike, an insertion alone has no signed circulation, and the chance of other endpoint hits anywhere is at most 2r. If the edge is like, the derivative vanishes unless the origin colors at s differ. Let p_i(s) be the probability the occupant of i came from another bin. Then sum_i p_i(s)=ED_s≤2W. Summed over like edges the integral of rates times p_i+p_j is ≤2rW by homogeneity in time. Hence Var J ≤ C r W ≤ C' r ED. This bound uses a *crossing* activity, not all attempts inside bins. If ED outside a factor-two enlargement of the gate, concentration eliminates the null. Inside, use Chebyshev on J. A vanishing r that is not quantified in advance does not automatically supply a common test.

The two-color lower bound uses the exact path identity against ordinary neighboring swaps with rate x/3 per edge and site load 2x. It applies even with complete binary time resolution, one fixed binary marking. The procedure for three and four colors uses only the endpoint.

----GPT
