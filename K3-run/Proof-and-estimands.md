# What the smooth-field test establishes

All statements here condition on a fixed roster of initial structures, particle names, partitions and observed elapsed times fixed independently of the tested launches. Letters with a subscript $G$ refer to a different observable built from groups. All ceilings are recomputed on those groups.

## Which simulator is being tested?

Two printable supplements extend this note. The [rank construction](Rank-sharpness.pdf) attains the equal-cell comparison bound with two total orders. The [velocity derivation](Block-velocities.pdf) permits arbitrary dependence on the entire tuple of velocities in a group, with the exact global energy and momentum constraints. Both came after the recorded decisions. The original definitions and limits are preserved.

At fixed structure let the unwrapped displacement of group $G$ satisfy
\[
 U_G=\Phi_G A_G + E_G.
\]
The columns of $\Phi_G$ are one and the sine and cosine at one box period on each axis evaluated at the initial points. The coefficient matrix can be random, can depend on the innovations and can even differ among groups. The only restriction concerns the **residual representation**. It is a measurable function of a finite collection of independent inputs. Each input has a fixed set of possible final recipient groups. This includes effects propagated indirectly through a graph. The basic null allows at most one recipient group in the entire system. It permits arbitrary dependence among particles in that group. A stronger conclusion requires rejecting the larger null with at most one recipient group per initial cell, across all cells.

Choose disjoint groups inside each cell without looking at the endpoints. Retain a single score for each group,
\[
 s_G=\frac{\|(I-P_G)U_G\|_F^2}{d(|G|-2d-1)},\qquad
 P_G=\Phi_G(\Phi_G^T\Phi_G)^{-1}\Phi_G^T .
\]
Numerically we compute the projector by thin QR. Since $(I-P_G)\Phi_G=0$, each score depends on $E_G$ alone. In particular the possible recipients cannot increase through this processing. This also covers a global field with common coefficients plus any simulator in which a given noise input reaches only one residual particle per cell. The primary null at group level allows a private group to be internally collective. Rejecting it means that some input must reach more than one group, unless the proposed representation itself fails.

The argument covers a finite linear span of **additive displacement vectors**. Wrapped endpoints, nonlinear deformation of the reference coordinates, shorter modes, shared normalization of the residuals and arbitrary conserved velocities are outside the argument unless separately justified. Euclidean group scores are invariant to a common orthogonal rotation of the residual components. A shared scale strictly increasing all scores in the same ordering class does not change their ordering.

## Derivation

Index eligible same-class, different-cell comparisons by $e=(i,j)$. Resolve ties by fixed ID. Define $H_e$ as the indicator that $i$ outranks $j$, $b(i)$ as the initial cell, $n_\alpha$ as the number of units of class $\alpha$, and $v_e=(e_{b(i)}-e_{b(j)})/n_\alpha$. For the group observable there is one class and one unit per retained group. Summing normalized ranks within each cell gives
\[
 Y=\text{constant}+\sum_e v_e H_e.
\]
Within-cell pair contributions cancel because one endpoint always outranks the other. For iid launches set $W=\|Y-Y'\|^2$ and $D=\sum_e d_e(H_e-H_e')^2$, with $d_e=\lambda_\alpha/n_\alpha$ as in K3. Then $E W=2\operatorname{tr}(\operatorname{Cov}Y)$ and $E D=2\sum_e d_e\operatorname{Var}H_e$.

In detail, ranks start at one and contribute $(R_i-1/2)/n_\alpha$ to the map of the initial cell. Let $p_c=n_{\alpha c}/n_\alpha$. For each species round the largest of the following eigenvalues up to the nearest multiple of $10^{-6}$ to obtain $\lambda_\alpha$,
\[
 \max_{b:p_b>0}\lambda_{\max}\!\left\{\sum_c p_c(e_b-e_c)(e_b-e_c)^T\right\}.
\]
A species in one cell contributes no comparisons. The weight of all eligible pairs in a start is $\sum_\alpha\lambda_\alpha(n_\alpha^2-\sum_b n_{\alpha b}^2)/(2n_\alpha)$. Round this up to an integer and take the largest over starts for $B_D$. The production code solves the star eigenvalue equation with exact rational comparisons. The separate check takes eigenvalues of the cell matrices directly and uses a rational test at a potential rounding tie.

Expand every $H_e$ in its orthogonal product-space decomposition over nonempty subsets $S$ of input coordinates, plus a constant. For example,
\[
 H_{e,S}=\sum_{T\subseteq S}(-1)^{|S|-|T|}E[H_e\mid X_T].
\]
Independence makes components orthogonal across distinct subsets. For any one chosen input $j\in S$, a component involving an edge with neither endpoint reachable from $j$ vanishes. Thus the squared norm for this component is bounded using **all** edges incident on the recipient set $R_j$,
\[
 \left\|\sum_e v_e H_{e,S}\right\|^2\le
 \lambda_{\max}\left(\sum_{e:\ e\cap R_j\ne\emptyset}
      \frac{v_ev_e^T}{d_e}\right)\sum_e d_e H_{e,S}^2 .
\]
This is the squared spectral norm of the matrix with columns $v_e/\sqrt{d_e}$. Sum over components and take expectations. For one recipient the matrix is a cell star whose norm is at most one by the definition of $\lambda_\alpha$. Upward rounding the normalizer on the $10^{-6}$ grid preserves the inequality.

For completeness, let $m_{\alpha b}$ be the count of possible recipients in cell $b$ and class $\alpha$, $m_b=\sum_\alpha m_{\alpha b}$, $h=\sum_b m_b$ and $r=\max_b m_b$. Put $c_b=\max_\alpha n_{\alpha b}/(n_\alpha\lambda_\alpha)$, $L_1=\sum_b c_b$, $\rho=\max_b c_b$, $M=\max_b\sum_\alpha n_{\alpha b}/\lambda_\alpha$. The union of incident edges is a Laplacian with weights between distinct $i,k$ equal to
\[
 w_{ik}=\sum_\alpha\frac{m_{\alpha i}n_{\alpha k}+n_{\alpha i}m_{\alpha k}-m_{\alpha i}m_{\alpha k}}
                                {n_\alpha\lambda_\alpha}
 \le r c_k+\rho m_k.
\]
The negative term removes edges counted twice. Subtract the eigenvector equations at a maximum and a minimum of a nonconstant top eigenvector. The two differences multiplying $w_{ik}$ and $w_{jk}$ are nonnegative and sum to the range. Bounding both weights by $r c_k+\rho m_k$ and dividing by that range gives $r L_1+h\rho$. The sum of $h$ single stars gives $h$. The full comparison Laplacian equals a diagonal with entries $\sum_\alpha n_{\alpha b}/\lambda_\alpha$ minus positive semidefinite outer products, giving $M$. For $r=1$ take the minimum of the three bounds, then the maximum over structures. With $B$ occupied cells the largest admissible $h$ is $B$.

Therefore $\Xi_G=\sum_s E_s W_G/\sum_s E_s D_G\le 1$ under private group inputs when the denominator is positive. Under the spatially restricted alternative the ceiling becomes $\max_s \min(B_s,L_{1s}+B_s\rho_s,M_s)$. The same derivation holds without projection for raw single-site ranks. It is an application of Voyager K3 Supplemental Material S1 and its spatial extension, with a change of measurement. The finite-span cancellation is the additional step.

## An interpretation that requires no model for the inputs

This is the K3 finite shared-endpoint bound from the supplied R2 Supplemental Material, section on four distinct sites. Put $t_e=v_e(H_e-H'_e)$. Write
\[
 Q=\sum_i\left\|\sum_{e\ni i}t_e\right\|^2-\sum_e\|t_e\|^2,\qquad
 R=W-Q=\sum_{e,f:\,e\cap f=\varnothing} t_e^Tt_f .
\]
The subtraction removes the second copy of each diagonal. The remaining products with one common site occur exactly once per ordered pair of edges. The expectation of each disjoint product is twice the corresponding signed, spatially weighted covariance in a single launch. Edges of different species automatically have distinct endpoints. In the projected view an endpoint denotes a disjoint group. The signed fraction $F=\sum_s E_s R/\sum_s E_s W$ is different from either a variance explained by some inputs or the loss upon changing species partners.

In one species extend $d_{ij}=H_{ij}-H'_{ij}$ antisymmetrically and put it equal to zero within cells. This $d_{ij}$ is a signed change, distinct from the positive comparison weight $d_e$. Let $K=\sum_{i<j}d_{ij}^2$. Expanding the two types of cell coordinates at each endpoint gives
\[
 n^2 Q_\alpha=A+B-2K,\qquad
 A=\sum_i(\sum_j d_{ij})^2,\quad B=\sum_{i,c}(\sum_{j\in c}d_{ij})^2 .
\]
The complete graph incidence matrix has squared norm $n$, so $A\le nK$. Cauchy–Schwarz in each destination cell charges each changed comparison at most the sum of its two cell counts. Thus $B\le(n_{(1)}+n_{(2)})K$ using the two highest counts in this species.

For the lower bound, match successive occurrences of each cell in the two sorted lists. Initially there are no internal inversions. Then $A$ equals twice the sum of the initial rank gaps of all inversions, by expanding the squared difference of the two rank vectors, and is at least $2K$. To reach the actual labeling, reverse a within-cell sorting procedure on the second list. For two same-cell names in their original relative order let $S,T$ be the sets of outside names between them in the first and second list respectively. Swapping those names increases $A$ by $2|S||T|$ and $K$ by $2|S\cap T|$. Thus $A-K$ never decreases. Applying this same argument to each two-cell suborder and adding gives $B\ge K$. It follows that
\[
 0\le Q\le b_*D,\qquad
 b_*=\max_{s,\alpha}\frac{n+n_{(1)}+n_{(2)}-2}{n\lambda_\alpha},\qquad
 1-\frac{b_*}{\Xi}\le F\le1 .
\]

The [numerical audit](post/endpoint_bound.py) checks every realized launch pair and computes the geometry constant from cell occupancies. This is an additional transformation of the same lower limit on $\Xi$. The dense raw and projected constants are 1.09144 and 1.06920. Their separate 99% lower bounds on the signed disjoint fractions are 0.74173 and 0.05147. The observed fractions are 0.86856 and 0.53370. A positive disjoint contribution alone does not reject the one-recipient-per-cell class. The less dense raw result illustrates this distinction.

## Why ordinary neighbor subtraction needs separate controls

In the ordinary cage observable the vector of a single original particle contributes to the processed vector of every site listing it as a neighbor. A private raw input can reach multiple scored units in a single cell after this operation. A rank ceiling for processed independent scores cannot exclude the corresponding raw-vector generator. The ordinary cage contrast is paired against vector controls **processed identically**. Its species retrieval can rise well above chance on independent raw draws because the two sets of processed maps can use the same raw inputs.

### An exact counterexample

Take one species, two occupied cells and $m$ sites in each, with the $m-1$ nearest neighbors of each site being the other sites of that cell. Give cell B the fixed unit vectors at successive angles $2\pi j/m$ in a plane. Their sum is zero. All vectors in cell A are zero except one, which independently takes values $0$ and $2m e_1$ with equal probability at each launch. The single-site star in this balanced two-cell geometry has norm one.

Condition on the pair of launches drawing different values. For the raw scores, only the driver's $m$ comparisons against B reverse. Thus $D=m/(2m)=1/2$ and $W=2(m/(2m))^2=1/2$. After neighbor subtraction each B site has magnitude $m/(m-1)$. The A magnitudes are all zero in the low state, while the high state has one magnitude $2m$ and $m-1$ magnitudes $2m/(m-1)$. Consequently every cross-cell comparison reverses, $D=m/2$ and $W=m^2/2$. Identical draws give zero for both and cancel in the ratio. Raw $\Xi=1$ becomes $\Xi_{\rm cage}=m$. For the proposed 12-neighbor and six-neighbor filters these are exactly 13 and 7. The admissible raw one-per-cell ceiling is 2 in each case.

This is a simulator counterexample. No hard-sphere realization of those vectors is needed for a statement about arbitrary raw scores. Uniformly rescaling all vectors leaves the ratios unchanged. See [the executable check](src/proof_check.py) and [its output](results/proof-tests.json).

## Probability experiment and exclusions

A launch pair is an estimator, not a new independent structure. All pairs enter descriptive means. For the fixed-time confidence limit use disjoint pairs inside each matching. Let $B_D$ be a common upper bound for $D$, $u>0$, and $0<\beta\le1$. Each factor $1+\beta(W/u-D)/B_D$ is nonnegative. Under the ratio null the mean of its expectations over starts is at most one. Products within a matching factorize by launch independence. Arithmetic averaging over predetermined matchings preserves each expectation without assuming independence between matchings. The geometric mean over independent starts is bounded by the arithmetic mean of the expectations because each start has the same number of disjoint pairs. A mixture over common bets therefore has expectation at most one. Invert with the Markov threshold 100 for each primary 1% claim. The archived G8 calculation instead multiplies by the product of the observation-delay prior masses, uses its registered cap 8192 and threshold 80, and is shown separately.

If a restricted emulator matched the two aggregate means within relative error $\epsilon$, it would satisfy $\Xi_{\rm model}\ge\Xi_{\rm MD}(1-\epsilon)/(1+\epsilon)$. With ceiling $a_1$ and lower confidence limit $l$, at least one relative error is at least $\max(0,(l-a_1)/(l+a_1))$. This is a constraint on the two totals together. It says nothing about uniqueness of a stochastic mechanism or the order of the microscopic forces.

## Role of the emulator

The one-site generator maps a normal scalar and an independent uniform direction into a displacement. Both length and vector sources are standardized linear combinations of private and shared Gaussians. For any deterministic weights normalized in squared norm, each scalar has variance one and each direction's pre-normalization vector has covariance $I_d$. The two channels use independent source arrays. Hence P, S and L share the same conditional one-site law exactly. S permits at most one recipient per initial cell. The neural network evaluates once on the fixed geometry, so no stochastic input can propagate through it. A center-of-mass correction **after** generating displacements would violate this reasoning.

The graph model is a generator of endpoint statistics. Independently generated endpoint vectors need not define a legal nonoverlapping hard-sphere trajectory. We report penetration and neighbor loss as diagnostics. A generator can satisfy a rank target and still make physically impossible predictions.

## Constrained velocities at the new hard-sphere starts

The velocity sampling in release.py is an orthogonal Gaussian projection onto zero total momentum followed by a fixed radial rescaling. It is uniform on the sphere in the resulting subspace. Its squared radius is $3N$. In the units of Ranks SM S2 one takes $T=N/(N-1)$. The radius does not enter the bound. Positions are fixed and fresh projected Gaussian draws are independent of the other latent inputs.

I checked Ranks SM 02_geometry.tex through the velocity proposition and its proof, and [Carlen, Geronimo & Loss](https://arxiv.org/pdf/0705.3729) Eqs. (7.10) and (7.11) and Theorem 8.1. For $j\ge 5$, the centered two-velocity correlation operator has spectrum in $[-1/(j-1),(5j-3)/(3(j-1)^3)]$. Resolving a sum of single-velocity functions into its constant and orthogonal directions in particle-index space gives the coefficient
\[
 C_j=1+\max\{1/(j-1),(5j-3)/(3(j-1)^2)\}.
\]
For an edge contrast depending on two velocities, project onto the sum of two single-velocity subspaces. In that subspace the individual squared norms sum to at most the squared norm of the projection divided by $1-1/(N-1)$. Apply the one-particle star bound, then the sum bound $C_N$ at each cell coordinate. In the orthogonal complement the edge residual has mean zero on fixing either velocity. On conditioning on one velocity, the other velocities have a translated, rescaled uniform sphere law. Using the sum bound for $N-1$ velocities and weighted Cauchy–Schwarz at each cell, counting each edge twice, gives the second coefficient. A final Cauchy–Schwarz on the two pieces yields
\[
 a_{\rm kin}=\frac{C_N}{1-1/(N-1)}
     +2C_{N-1}\max_b\sum_\alpha\frac{n_{\alpha b}}{n_\alpha\lambda_\alpha}.
\]
For the additional independent inputs with fixed one-recipient-per-cell sets, hold velocities fixed and use the union-of-stars proof above. Average the edge indicators over those inputs, then use the two-velocity bound on the conditional means. The law of total variance adds two budgets to form the original $D$ budget. Thus **the raw comparison uses $\max(a_1,a_{\rm kin})$**. The kinetic extension permits a score to use its own velocity. Dynamics propagating another particle's velocity through collisions need not satisfy this restriction. The code checks the actual ceiling on every new geometry, and reproduces the G6 geometry table.

For ballistic $U_i=t v_i$, disjoint-group projection removes the common subtraction of the sample mean. The normalization and lag multiply all group scores by a common positive constant. The grouped rankings therefore coincide exactly with those from independent Gaussian velocities before projection onto the sphere. [kinetic.py](src/kinetic.py) checks this for fresh independent draws at each structure. This special cancellation does not license assuming independent group innovations for arbitrary nonlinear functions of the group velocities. The grouped claim remains restricted to its stated representation.

The [block extension](Block-velocities.pdf) uses a different argument for arbitrary nonlinear own-group velocity effects. It bounds the two-block conditional expectation operator and then applies the variance projection to comparisons. For the original dense roster the conservative kinetic ceiling becomes 1.09874 for private extra inputs. The within-cell covariance restriction becomes 1/396 for independent extra inputs reaching at most one group in each cell. The original independence-based hypergeometric p-value cannot be used under these velocity constraints. [Rational arithmetic and checks](post/block_bound.py) · [Numerical inputs](results/block-velocities/constants.csv) · [Dense consequences](results/block-velocities/HS58.csv).


## An additional finite experiment on two disjoint comparisons

This was designed **after** the warm pilot. It has its own targets and local locks [11](locks/11-disjoint-pairs.md) and [12](locks/12-quartet-size.md). Its two variants use the same trajectories as the K3 measurements.

For four distinct groups form two comparisons $X=1\{s_1>s_3\}$ and $Y=1\{s_2>s_4\}$ with fixed ID tie breaks. Work after removing the seven specified columns. Even a release-dependent common strictly increasing transformation of all group scores leaves both variables unchanged. The disjointness matters. Under globally private residuals the four groups have disjoint sets of possible inputs. Under one group per cell per input this still holds when **all four groups lie inside the same cell**. In either situation the two Bernoulli comparisons are independent, conditional on structure. Unknown, site-dependent score distributions are allowed.

Condition on each comparison's total number of successes $k,m$ in $\ell$ iid launches. Its successful columns are a uniform subset of the corresponding size. Hence the count $H$ of joint successes has mass
\[
  P(H=h\mid k,m)=\binom{k}{h}\binom{\ell-k}{m-h}/\binom{\ell}{m}.
\]
For the global-private test, the measured strata are disjoint quartets and independent preparations. Their generating functions multiply conditional on these counts. For the per-cell test, form such a product only over independent starts, for one fixed cell index at a time. Multiplying the minimum of the resulting 27 p-values by 27 is valid by the union bound even for arbitrary dependence across cells. We test for positive concurrence. A failure to reject need not indicate independence.

The exact finite law is evaluated numerically. If $K(t)$ is the sum of conditional log moment-generating functions, exponentially tilt the mass of the total so that its mean is the observed total $h$ when this is above the null mean and strictly inside the support. Convolution then needs accurate values near its center. Undo the tilt using
\[
 P(H_{\rm tot}\ge h)=e^{K(t)-th}\sum_{j\ge0}e^{-tj}P_t(H_{\rm tot}=h+j).
\]
The prefactor is a conservative upper bound. At the top of the support multiply the top masses. The code checks enumeration of all subsets in a small experiment and binomial examples through log10 probability below −1,400. See [numerical checks](logs/quartet.txt).

**A counterexample to pooling cells under the larger null.** For a matched pair of cells, put scores $1+U,1+V$ on the left and $1-V,1-U$ on the right for independent uniform $U,V$ in $[-1,1]$. Each input reaches one group per cell. The two cross-cell comparisons coincide on every launch, as both test $U+V>0$. Any desired nonnegative score is realizable by scaling a vector orthogonal to the sampled basis in the corresponding group. This gives strong cross-cell concurrence under a legal one-per-cell generator. The two inside-cell scores are independent. The executable experiment in [quartet.py](src/quartet.py) uses different inputs for each matched quartet. No random permutation beyond conditioning on the observed counts enters the reported p-values.

### Interpreting the size of a departure

For each quartet and two iid launches the mean of $(X-X')(Y-Y')/2$ is $\operatorname{Cov}(X,Y)$. Average this statistic over quartets within a start to get $Z\in[-1/2,1/2]$. The same construction with disjoint launch matchings and factors $1+\beta(Z-c)/(1/2+c)$ yields an e-value for mean covariance at most $c\ge0$. Each factor is nonnegative and nonincreasing in $c$. Invert at 200 for an individual 99.5% lower limit on the positive part of the mean covariance. The calculation allows arbitrary dependence between quartets at a start, even under the alternative. A lower limit $l>0$ implies at least a fraction $4l$ of dependent comparisons, with equal start weight and equal weights for quartets within a start. Independent pairs contribute zero and any Bernoulli covariance is at most $1/4$. In an exactly matching independent-source representation with fixed recipients, dependence requires at least one input common to the two comparisons. Many comparisons can involve the same source.

There is a distributional version. For any two probability laws $P,Q$ on a pair of bits write $P_t=tP+(1-t)Q$ and $a_t,b_t$ for the two means under $P_t$. The derivative of covariance with respect to $t$ is the integral of $(x-a_t)(y-b_t)$ against $P-Q$. Its range on the four possible bit pairs has width at most one. Indeed, the difference between any positive corner and any negative corner is one of $a_t,1-a_t,b_t,1-b_t$. Thus the absolute change of covariance is at most total variation distance, by integration over $t$. For a product law $Q$, the covariance is zero. The same $l$ lower-bounds the mean total variation discrepancy of the quartet laws from any product fit. It cannot be interpreted as a relative error in regional variance.

A failure of global privacy concerns dependence shared beyond an individual group. Even a binary comparison that never reuses a site can depend on a source seen by a comparison in a different cell. The within-cell test is the one relevant to the larger reach class. Neither calculation identifies mechanical causation.


## Precision after a nonrejection

The fixed-roster group test can have low power. To quantify the size still compatible with a negative result, the auxiliary calculation in [upper.py](src/upper.py) uses $M=\max_{s,b}\sum_\alpha n_{s,\alpha b}/\lambda_{s,\alpha}$ and a common $B_D$. The full incidence Gram equals a diagonal matrix minus a sum of positive semidefinite outer products, hence $W\le M D$ for every pair. For $0<u<M$ the factor
\[
 1+\beta\frac{uD-W}{(M-u)B_D}
\]
is nonnegative and nondecreasing in $u$. The matching product and common-bet mixture argument applies to the null that the ratio of expectations is at least $u$. Inversion gives a one-sided upper limit. The supplementary lower and upper limits are each pointwise. Two 99% one-sided limits together give at least 98% coverage before any further multiplicity adjustment. The descriptive bootstrap over starts has a different target and assumptions.


## Perfect retrieval can be introduced by the measurement

Here is a private Gaussian example with the **same 12-neighbor rule** as in the fresh simulations. It explains a risk of interpreting the filtered retrieval statistic. No inference about the specific liquid is needed for the argument. The example is a property of the measurement. It is not a proposed equilibrium packing.

Place a well-separated cluster of 13 sites inside each cell, with six A and seven B. Scale up the box and grid together. Draw every raw displacement independently from the same three-dimensional standard normal. In the ordinary filter every site uses the other twelve. After subtracting their mean, all filtered vectors in a cluster are proportional to $x_i-\bar x$. On standardizing, each coordinate of any distinct pair has correlation $-1/12$. The normalized squared lengths have a common chi-square distribution. Let $F$ be its CDF and put
\[
 c=\mathrm{Cov}(F(\|Y_i\|^2),F(\|Y_j\|^2)).
\]
This is strictly positive. Reverse the sign of the second vector without changing its length. The two vectors then have a bivariate representation $\sqrt{r}Z+\sqrt{1-r}Z_i$ and $\sqrt{r}Z+\sqrt{1-r}Z_j$ with independent three-dimensional normals and $r=1/12$. The covariance is the variance of the common conditional mean of the percentile given $Z$. This mean varies with $\|Z\|$, by the noncentral chi-square law. No joint positive-correlation representation for all 13 sites is needed.

As the number of cells grows, the empirical CDF of the score in each species converges uniformly to its population CDF, because the clusters are independent and of fixed size. One may first apply the law of large numbers on a finite CDF grid and then refine the grid. Thus replacing normalized ranks by population percentiles changes each cell map by a uniformly vanishing amount. With a fixed number $\ell$ of launches, the centered A-to-B inner products divided by the number of cells converge entrywise to
\[
  42 c \left(I_\ell-\mathbf{1}\mathbf{1}^{T}/\ell\right).
\]
The diagonal wins by $42c$ in every row. Partner retrieval tends to **one**. Raw retrieval and the independent-copy control have expectation $1/\ell$ by permutation symmetry and uniform tie splitting. The signed reassignment loss per cell tends to $4\cdot42c$. The regional variance per cell tends to $2(13/12+156c)$. Even when retrieval becomes perfect, the loss fraction tends to only 0.03411.

In [filter_example.py](src/filter_example.py) I integrated the conditional percentile against the common chi-square variable using a Poisson mixture and generalized Gauss–Laguerre quadrature. With $f=3/2$, $w=\|Z\|^2/2$ and $M\sim\mathrm{Pois}(wr/(1-r))$, the integrand for the conditional mean is the Poisson average of $1-I_{1/(2-r)}(f+M,f)$. Both 48 and 96 quadrature points give $c=0.0004697317$. [Finite panel check](results/measurement/synthetic-means.csv). This argument concerns the statistical coupling of two filtered maps and does not modify the raw G10 information statement.

### Matched empirical control

At a fixed set of recorded site vectors draw two independent arrays of particle-specific permutations, U and V. In the copied measurement the A output uses U on A and V on B. The B output uses U on B and V on A. The two species then use disjoint random variables. Each entire species map retains its original distribution under the private shuffle with ordinary neighbor subtraction, since every site still has an independent uniform permutation for that species' calculation. The difference in joint behavior isolates the use of the same vectors by the two measurement functions. It cannot be subtracted from physical MD retrieval or reassignment loss to estimate a physical fraction, since the inputs and rankings change jointly. See [the code](src/pairing_filter.py) and the [specified repetitions](locks/13-pairing.md).


## Which part is already visible in an overlap susceptibility?

A conventional check uses $H_i={\bf 1}\{\|u_i\|\le .30\}$ and $C=N^{-1}\sum_i H_i$. All variances in the following three expressions condition on one initial structure. Let
\[
 B_H=N^{-1}\sum_i {\rm Var}(H_i),\qquad
 C_H=N^{-1}\sum_b{\rm Var}\Big(\sum_{i\in b}H_i\Big),\qquad
 \chi_4^{\rm iso}=N\,{\rm Var}(C).
\]
Thus $C_H-B_H$ sums within-cell covariances of ordered distinct pairs divided by $N$, and $\chi_4^{\rm iso}-C_H$ sums the cross-cell ones. Their signs are not assumed. All three quantities have unbiased estimates from sample variances using denominator $\ell-1$. Independently permuting launch labels at each site has conditional expected susceptibility exactly equal to the estimated $B_H$ for either aggregation. For independent preparations the structural contribution $N{\rm Var}_s E_s C$ is estimated by $N\,s^2(\bar C_s)-\overline{\widehat\chi_4^{\rm iso}}/\ell$, because each estimated mean has sampling variance $\operatorname{Var}(C\mid s)/\ell$ within structure. This second decomposition is the law of total variance. See [Berthier and Jack](https://arxiv.org/pdf/0706.1044) and [Mahajan et al.](https://arxiv.org/pdf/2610.38375).

For independent inputs each reaching at most one final physical mark in a cell, every two within-cell marks are independent. Consequently $C_H=B_H$. If inputs can reach at most $h$ marks in the full system, then $\chi_4^{\rm iso}\le h B_H$ by applying Cauchy–Schwarz to each orthogonal product-space component. The same argument within cells gives $C_H\le r B_H$ if the per-cell maximum is $r$. These observations put the rank experiment in perspective. Conventional susceptibility can be sensitive even when the rank inequality has little power.

The marks above depend on absolute scale. For example, give every site a deterministic distinct length in $(.18,.20)$ and multiply all lengths on each launch by the same fair choice of 1 or 2. All immobility indicators are identical with variance $1/4$, so $\chi_4^{\rm iso}/B_H=N$. Every rank remains fixed, with $W=D=0$. Adding independent small perturbations before scaling can give random orderings while preserving the common binary response, with the rank law of a private generator. K3 permits arbitrary common strictly increasing recalibrations within species. This freedom makes the rank reach question different from a test on physical lengths. The overlap comparison in [overlap.py](src/overlap.py) uses the same trajectories and is descriptive.


## How much variance must be predictable from the shared inputs?

Take a particular independent-input generator, at a fixed geometry. Call an input broad when it exceeds the tested restriction on its possible recipients. For raw ranks this means that it can reach at least two sites in some initial cell. For the private-group null this means that it can reach at least two retained groups, wherever located. In the projected case use only the inputs to the residual representation after the specified additive fields have been eliminated. Let $\mathcal B$ be the sigma field generated by all broad inputs.

Write $W_0,D_0$ for sums of expected quadratic contributions over all nonconstant orthogonal components that involve **any** narrow input. They may also involve broad inputs. Write $W_1,D_1$ for the remaining components, which depend only on broad inputs. Sum over starts with the original weights. The first class obeys $W_0\le aD_0$ by choosing one narrow coordinate per component in the star argument. Here $a$ is the maximum of the applicable ceiling over the roster. The second class obeys $W_1\le M D_1$ by the full comparison Laplacian. Thus, for $M>a$ and $W_0+W_1>0$,
\[
 \frac1\Xi=\frac{D_0+D_1}{W_0+W_1}\ \ge\ \frac{1-f}{a}+\frac{f}{M},
 \quad
 f=\frac{W_1}{W_0+W_1}
 \ \ge\ \frac{M}{M-a}\left(1-\frac a\Xi\right)_+.
\]
Conditional expectation onto $\mathcal B$ keeps precisely the broad-only components and the constant. Thus $f$ is the ratio of traces of the centered regional variance of $E[Y\mid\mathcal B]$ and of $Y$, each summed over the fixed starts before division. The factor of two from independent pairs cancels. This is a property of each generator with a fixed independent-source representation. It is neither a count of particles nor an energy fraction. It differs from the observed reassignment loss.

If a candidate matches each MD expectation to relative error at most $\epsilon$, substitute the one-sided lower bound multiplied by $(1-\epsilon)/(1+\epsilon)$ for its ratio. The resulting bound concerns the candidate's own variance. The raw and two group interpretations in [share.py](src/share.py) are monotone transformations of the same primary limits. They provide no additional trial. There is no unmodified bound of this kind for the original raw inputs after overlapping cage subtraction.


## How sensitive is an exclusion to errors in the removed field?

This is an additional argument after the protocol lock. It does not change either threshold or claim a second discovery. It converts any one-sided lower bound on $\Xi$ into a necessary amount of order disagreement in a coupling.

Consider the same comparisons and partition on a fixed roster. For every launch couple the actual ranking to a hypothetical private-residual ranking with the same group definitions. Write $H$ and $H^0$ for their binary comparison vectors, $Y,Y^0$ for the regional maps, and $a$ for the applicable bound on the hypothetical ratio. The pairs $(H,H^0)$ have independent copies across hypothetical launches. Nothing requires independence between the two rankings in one coupling. Overbars denote averaged expectations over the fixed roster. Let
\[
 T=\overline{E\sum_e d_e |H_e-H^0_e|},\qquad t=\frac{2T}{\overline{E D}},\qquad
 M=\max_{s,b}\sum_\alpha n_{s,\alpha b}/\lambda_{s,\alpha}.
\]
Use the full comparison Laplacian bound on a single launch to get $\overline{E\|Y-Y^0\|^2}\le M T$. For two independent copies the mean square of the difference of these errors is at most $2MT$ by centering within each structure. A binary change of order between two launches differs from its hypothetical value only if the coupling changes at least one of the two bits. Thus $\overline{E D^0}\le\overline{E D}+2T$. Applying the triangle inequality in mean square to the two-launch map differences gives
\[
 \sqrt{\Xi}\le\sqrt{a(1+t)}+\sqrt{M t}.
\]
For a lower confidence bound $l$ on $\Xi$, every such coupling must therefore obey
\[
 t\ \ge\left(\frac{(l-a)_+}{\sqrt{Ml}+\sqrt{a(l+M-a)}}\right)^2.
\]
The squared denominator formula is obtained by taking the smaller root in $\sqrt t$ after rearranging. For the raw comparison use the one-per-cell ceiling. For projected groups the private bound is one. This is a necessary order cost relative to the mean number of weighted reversals between real launches. It cannot be read as the percentage of particles that must move, as an observed physical decomposition, or as the probability of error of one particular trained model.

For the projected score let $r_G$ denote its square root. A remaining unremoved field with projected Frobenius norm at most $3\delta$ per group can change $r_G$ by at most $\delta$ by the reverse triangle inequality. This uses ten particles, seven columns and three dimensions, so the normalizing square root is three. Hence order disagreement on an eligible pair requires $|r_G-r_{G'}|\le2\delta$ in the actual scores. Replacing the indicators in $T$ by these near-tie indicators gives an upper bound at the population level. Combining it with the required cost would exclude a class with a defensible uniform leakage envelope and a controlled upper limit on near-tie frequency.

[The sensitivity script](post/leakage.py) checks the inversion and uses a finite, enumerable coupling example. It also tabulates observed near-tie frequencies from the test panels. These empirical frequencies have no separate confidence guarantee. The data provide no physical upper bound on unremoved waves. This calculation identifies a gap between exact projection and a robust claim about arbitrary elastic motion. The empirical rows are a diagnostic of scale only.


### A deterministic stability radius for the observed rejection

A second route treats leakage as an adversarial perturbation of the observed scores. This is a **post-result sensitivity calculation**. It does not select a new lag, alter any group or constitute additional evidence against a physical wave model.

Suppose every launch amplitude $r_g=\sqrt{s_g}$ could differ by at most $\delta$ from the amplitude of an ideal residual. Every cross-cell order with gap strictly greater than $2\delta$ is fixed. Any remaining comparison is called ambiguous. For launch $j$ and cell $b$, let $l_{jb}$ be the number of certain wins for that cell and $u_{jb}$ the number of possible wins. The latter also includes every ambiguous comparison incident on the cell. Within-cell sums are constant. With $n$ retained groups and launch pair $j,k$ the regional total of every feasible perturbation satisfies
\[
 W^\circ_{jk}\ \ge\ \sum_b \frac{\max(0,l_{jb}-u_{kb},l_{kb}-u_{jb})^2}{n^2}.
\]
If $m_j$ is the number of ambiguous comparisons in launch $j$, then
\[
 D^\circ_{jk}\ \le\ \min\{D_{\max},D_{jk}+\lambda(m_j+m_k)/n\}.
\]
Here $D_{\max}$ equals the total weight of eligible comparisons on that start. Both inequalities can allow joint order patterns that no actual perturbation realizes, which makes the resulting guarantee conservative. The computed bounds treat gaps within an extra $10^{-12}$ as ambiguous.

Insert the lower W and upper D in the **original** matching products for the private threshold one. All factors are nonnegative. The resulting e-value floor is nonincreasing in $\delta$ and applies simultaneously to every feasible perturbed data array at that radius. If it is still at least 100, the original rejection would survive every such perturbation. A floor below 100 leaves the decision unresolved at that radius. It does not exhibit a perturbation that overturns the result. The number is a stability property of the sample. It does not estimate typical unremoved displacement or bound the actual physics of shorter waves.

The [calculation](post/robust_order.py) reconstructs all group amplitudes from the vector panels and checks the unperturbed pair totals. In six-group examples it also enumerates all orders consistent with the unambiguous relations at five perturbation sizes, checking the two inequalities on 473,068 pairs of total orders. For a uniform per-particle displacement error $\epsilon$, orthogonal projection is contractive. Thus $\delta=\sqrt{10}\epsilon/3$ is sufficient. No physical upper bound on $\epsilon$ is assumed.

