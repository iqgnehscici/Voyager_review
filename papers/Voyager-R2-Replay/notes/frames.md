# Why a finite first delay matters

R419–435. See trace.md and code/local_exact.py. F and A are the diagonal responses of unit group flags for a tagged patch. W=A−F. Pure, homogeneous, symmetric Poisson swaps have W averaged over an exponential time nonpositive, even in an open patch. The following results concern samples at instants, not occupancy integrated during exposure.

## A single connected graph fools every geometric lag

On the four bonds 01,02,04,13 and the bond 23 take respective rates 15,3,1,5,28. With subcells 4|23, Δ=1/6, we have W(Δ)>1.26·10⁻⁶ and F(Δ)<.000131 by exact arithmetic. On two extra tagged sites 5,6 add a swap at rate 18 and put these two sites together with 4. This gives subcells 456|23. Both F and A are multiplied by exp(−36t). Let H₀ be the unbridged generator on the regular representation. Insert 45 at rate ε=10⁻¹⁴. Its perturbation has norm 2ε. At Δ the change in F is at most 2εΔ and in W at most 4εΔ, by Duhamel. All diagonal values of F and A are nonnegative.

Let z be the F flag. It is orthogonal to constants and odd under the spectator transposition. With P the projector on the odd sector, H₀ restricted to P is at least 36. With Q the spectral projector of Hε below 32,
$$\|PQ\|\le 2\varepsilon/(36-32).$$
Indeed the map PQ from Q to P solves the Sylvester equation with right side $P(H_0-H_\varepsilon)Q$. Multiply this right side between $\exp(-tH_0|_P)$ and $\exp(tH_\varepsilon|_Q)$ and integrate for t≥0. Thus z's total spectral weight below 32 is at most $(\varepsilon/2)^2$. Any permutation on seven sites can be written using at most six arbitrary transpositions, each implemented on a path by at most eleven swaps. Telescoping, Cauchy and unitarity give $\|f-L_\pi f\|^2\le66^2\sum_e\|f-L_e f\|^2$ (counting edge repetition). Average over permutations. The spectral gap of Hε is at least ε/66². Therefore
$$\sum_{j\ge2}F_\varepsilon(j\Delta) \le (\varepsilon/2)^2\frac{6\cdot66^2}{\varepsilon}+
 \frac{e^{-6}(.000131)+2\varepsilon\Delta}{e^{32/6}-1}
 <1.7\cdot10^{-9}< e^{-6}(1.26\cdot10^{-6})-4\varepsilon\Delta.$$
For every q∈[0,1), $\sum_{j\ge1}q^{j-1}W_\varepsilon(j\Delta)>0$. Multiplication by 1−q gives the result for geometric frame numbers starting at 1. Starting at 0 gives another positive factor q for 0<q<1. The margin tends to zero as q→1. Neither a macroscopic false signal nor the need for a bridge as small as this one follows.

## All laws with a positive minimum delay

Suppose a probability law has a nonzero positive-time part with essential infimum a>0. Rescale the five-site rates so that W(a)>0. By continuity W≥c>0 on [a,a+δ]. The mass p on [a,a+δ/2] is positive. An extra swap at rate r multiplies W(t) by exp(−2rt). Its expectation is at least exp(−2r(a+δ/2))[cp−exp(−rδ)], positive for sufficiently large r. An atom at zero contributes nothing. Adding a sufficiently small bridge preserves positivity by dominated convergence. Rates and host may depend on the law. This obstruction for unbounded rate classes is not a characterization of all delay laws with support accumulating at zero.

## Safe reporting with sampled frames

For K=ceil(T/Δ), T exponential of rate s, let u=sΔ, q=exp(−u). Write subscript g for the geometric mean. A is decreasing and F convex decreasing, so
$$A_g\le A_{\rm exp}\le F_{\rm exp}\le F_g+\kappa(1-F_g),\quad
\kappa=1-(1-e^{-u})/u.$$
For the last inequality interpolate F on each bin. The conditional mean fraction of the upper-time endpoint is η=1/u−q/(1−q). Summing gives ηF_g+(1−η)(1−q+qF_g). For the first J terms only, use the partial A sum and F sum plus q^J. For a common independent positive attenuation multiply all means by it, and use 1 as an upper bound for the zero-time mean. Misidentification dependent on outcome requires independent error control.

One-frame sharp scalar envelope. A normalized nonnegative spectral measure gives y=E x at frame Δ and $E g_u(x)$ at exponential delay with $x=e^{-\Delta\lambda}$, $g_u(x)=u/(u-\log x)$, extended by zero at x=0. Derivatives give $g''=u(2-u+\log x)/(x^2(u-\log x)^3)$. The convex minorant is y for u≥1, otherwise the tangent $u e^{1-u}y$ from 0 up to $e^{u-1}$ followed by g. The concave majorant is g for u≥2. Otherwise g is used up to $x=e^{-a}$, then its chord to 1, where a>2−u solves $u(e^a-1)=a(u+a)$. Tangency and the single inflection give uniqueness. Endpoint or tangency mixtures attain the limits, allowing λ→∞. Use the minorant at A(Δ) and the majorant at F(Δ). Scalar optimality without joint graph constraints does not imply a good detector. The 09 patch tests show how much power can be lost.
