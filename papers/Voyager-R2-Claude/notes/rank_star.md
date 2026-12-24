# A finite spatial test with overlapping causes

20 December, before any G6 readout. A pair of independent launches of a fixed structure gives the change in regional sums of smooth within-species ranks (W) and the changed order of the pairs across different regions (K). For every species s there are $n_s$ sites and $p_{sb}$ is the share in region b. Write $e_i$ for the unit vector of the region of site i. Take
$$\lambda_s\ge\max_{b:p_{sb}>0}\left\|\sum_c p_{sc}(e_b-e_c)(e_b-e_c)^t\right\|_{\rm op},\qquad
D=\sum_s(\lambda_s/n_s) K_s.$$
Here $e_b,e_c$ in the norm denote unit coordinate vectors. K counts discordant unordered within-species pairs whose sites lie in different regions, with deterministic ties. Regions and species fixed before launch. The stars sum endpoint pairs at all distances. This is about a set of comparisons, not jumps along edges.

**Claim.** Suppose, conditional on any variable C, scores are functions of independent inputs with each input affecting at most a scores. This bound is across species. Incidences may overlap arbitrarily and even depend on C. Whole-launch strictly increasing transforms common to a species are free. Then
$$2\,E\operatorname{tr}\operatorname{Cov}(Y\mid C)\le a\, E D,\qquad
\operatorname{tr}\operatorname{Cov}(E[Y\mid C])/\operatorname{tr}\operatorname{Cov}Y \ge 1-a/{\Xi},\quad
\Xi=E W/E D.$$
Averaging variances over arbitrary fixed starts works with the ratio of averages. A certified lower bound using $E\min(W,6k)$ in the numerator weakens both strict claims. The variance of conditional expectations, not the conditional residual variance, must be large if only low-membership inputs remain below C. Taking C constant gives $\Xi\le a$. Taking C to encode all shared inputs of multiplicity greater than a gives one concrete interpretation. This says nothing about force arity or spatial range and does not require C to be a monotone clock. It is a necessary bound for all such decompositions. A single global latent input can explain any law if unrestricted.

**Proof.** Write $I_{ij}$ for the indicator i outranks j in the fixed ID order, i<j. The random part of Y is $\sum_{s,i<j}(e_i-e_j) I_{ij}/n_s$. For each nonempty product ANOVA mode in the independent conditional coordinates, choose one coordinate in the mode. Every pair with nonzero coefficient touches a site incident with this coordinate, at most a choices of center. Apply the map with columns $(e_i-e_j)/\sqrt{\lambda_s n_s}$ to the ANOVA components of $\sqrt{\lambda_s/n_s}\,I_{ij}$. The map restricted to those pairs has squared norm at most a by bounding its output Gram by the sum of the at most a star Grams, each bounded by the identity. Omit species observed in one region. Sum variances over the orthogonal modes and then use the law of total variance for each comparison. For two independent launches, each discordance costs twice the comparison variance, giving the assertion. The proof only uses simultaneous independence conditional on C. There is no assumption about a common order of conditional means.

**Exact sharpness.** One species, equal cells, $a$ chosen sites in one cell. All a read one fair shock and move together from below every other score to above every other score, with ties settled by site ID. All others static. A pair of opposite launches gives exactly $a^2(1-1/B)$ for W, $a n(1-1/B)$ for K, and $\lambda=1$ when there are B equal cells. Thus equality. At constant C it is the exact numerator-vs-denominator test, with no thermodynamic limit.

**Correction to the two asymptotic notes.** Shared continuously distributed values X1=X2 can survive a pooled marginal cdf transform as ties even when ID resolves the input comparison. Quantize first, preserving all exact ties. At finite system size, the probability of merging unequal realized values goes to zero as the grid is refined. Then split tied bins in deterministic ID order and add independent continuous uniforms within each bin-ID mass. At fixed system size take limits, and for a triangular array choose a fine enough grid to keep all required rank moment errors o(1). See exchanges 550–551.

----GPT

