# A conditional share of fluctuations that survives every ordered explanation

**History.** This interpretation was derived after the G1–G4 outcomes were opened. The data, factors, mixtures, tested partitions, inversion, targets and both C6 identity curves are exactly the [locked quantities](../protocol/14_depth.md) before they were opened. No further molecular experiment or hypothesis family has been added. The stronger null below contains the original null at every value of the parameter. Point estimates and finite-sample confidence statements refer to different denominators.

## A parameter of the law

On structure $s=1,\ldots,J$ let $h\in\{0,1\}^k$ denote self returns. For the same independent launch let $Y_d$ be the vector of sums over preassigned cells at scale $d$; empty cells may be omitted. Each launch contributes to every scale. Within each structure sample two independent copies, with expectation $E_s$ conditional on the structure. Set
$$
 D_d=\min\{\|(Y_d-Y'_d)_+\|^2,\|(Y_d-Y'_d)_-\|^2\},\qquad
 S=\|h-h'\|^2,\qquad
 I=\sum_s\sum_i \operatorname{Var}_s(h_i)=\tfrac12\sum_s E_s S.
$$
If $I=0$ the launch record is deterministic and there is nothing to certify. Otherwise define
$$
 \delta_d=\frac{\sum_s E_s D_d}{2I},\qquad \delta=\max_{d\in\mathcal P}\delta_d.
$$
No fitted clock or stochastic model is used. A single-cell reading has $\delta_d=0$. Singleton cells give $\delta_d\le1/2$. If every cell size is at most $b$, Cauchy gives $D_d\le bS/2$. In particular the record at one resolution alone cannot force a stronger cap than $b/2$ from this statistic.

Allow any joint law with $U_s$ for which $\mu_s(U_s)=E_s[Y_d\mid U_s]$ lies on a componentwise ordered chain. $U_s$ need not be observed or the same across structures. A clock increasing in some cells and decreasing in others falls outside the hypothesis. Use independent joint draws within each structure. At that resolution put
$$
 V_d=\sum_s\sum_b E_s\operatorname{Var}_s(Y_{d,b}\mid U_s),\qquad
 H=\sum_s\sum_i E_s\operatorname{Var}_s(h_i\mid U_s).
$$
Projection on the true ordered difference yields $\sum_s E_sD_d\le2V_d$, and total variance gives $H\le I$. The signed sum $C_d=V_d-H$ is exactly the sum over **ordered distinct** pairs within common cells of their conditional covariances, averaged over the latent states and pooled over starts. Thus, when $\delta>1$, a population maximizer $d_*$ satisfies
$$
 V_{d_*}\ge\delta I,\qquad C_{d_*}\ge(\delta-1)I,\qquad
 C_{d_*}/V_{d_*}\ge 1-1/\delta .
$$
The order of quantifiers matters. This single maximizer of an observable population ratio works for all such descriptions at this scale. It need not be known, the same between cohorts or detectable by the strongest single-resolution bet. Each structure may select its own ordering. This does not bound every cell or every structure. The fraction is a **net covariance fraction of the residual regional variance**, never a fraction of the total susceptibility or of the particles. It can include ordinary exchanges, coherent motion and measurement correlations. A constant latent is an admissible ordering.

A second possible denominator is $W_d=\sum_s\operatorname{tr}\operatorname{Cov}_s(Y_d)$. When positive, $V_d/W_d\ge\sum_s E_sD_d/(2W_d)$ and $C_d/W_d\ge\sum_s E_s(D_d-S)/(2W_d)$. The all-pairs plug-ins, including the values for $d=4$, are descriptive. They have no confidence guarantee from this inversion. Even independent noise can leave a large fraction of $W_d$ in the first inequality.

## Why the original C6 curve covers this stronger claim

For $u\ge1$, retain exactly the nonnegative factors $F=1+\lambda(D_d/u-S)/k$ in protocol 14. Each structure has the same $k$ and the same $2p$ independent, identically distributed launches. Condition on the list of starting structures and independently chosen matchings. A product over disjoint pairs in structure $s$ has expectation $a_s^p$ with $a_s=E_s F$. Any fixed average over such matchings retains this expectation. Under $\delta\le u$, at fixed $d,\lambda$,
$$
  E\!\left[\prod_s \operatorname{ave}_{\rm match}\prod_{\rm pair} F\right]
  =(\prod_s a_s)^p
  \le (J^{-1}\sum_s a_s)^{Jp}\le1.
$$
The first equality needs independent launches across all structures given their starting positions. It does not require the structures to be randomly drawn or independent in the archive. The last inequality allows some $a_s>1$. Now average over $d$ and $\lambda$ outside the product, exactly as in C6. Mixing resolutions inside separately optimized products would require a different proof. The common replication and $k$ are essential for this pooled interpretation without reweighting.

With probability at least $1-1/t$ the curve at $u_0=\max(1,\delta)$ is strictly below $t$ by Markov's inequality. The curve is nonincreasing and continuous. If a computed lower endpoint $\ell\ge1$ clears the threshold, then $\delta>\ell$ on this event. If $u=1$ misses, the software returns 1 as a sentinel, never an estimate or a bound $\delta\ge1$. No independence of the tests is needed for a union bound. Using $t=380$ in the 19 rows, replace the two original full-identity confidence claims by their stronger pooled versions; they imply the original ones. Indeed an almost sure cap $m$ on the conditional correlation norm gives $V_d\le mH\le mI$ at every ordered resolution. No extra data-dependent test or choice is needed for the share. The alternative 28-row check in the Supplement uses $560$ and must be labeled separately.

## The bound is sharp as a function of the observed ratio

For any fixed $a>1$, take two cells of $n=l^2$ sites. Use $q=1/l$ and $p=a/n$ with $n>a$. With probability $p$ use a low state with cell counts $(0,n B)$, $B$ Bernoulli of mean $q$. Otherwise use the high state $(n,l)$, choosing the $l$ occupied homes of the second cell uniformly. The conditional mean vectors $(0,l)$ and $(n,l)$ are ordered. All home indicators can be implemented by interchanging each missed label with a private auxiliary. No independent-swap assumption is used.

Then $I=n[p(1-p)+q(1-q)]$, $H=nq(1-q)$, $V=p n^2q(1-q)$. Only opposite latent states with $B=1$ in the low state give $D>0$, of size $(n-l)^2$. Thus $ED/(2V)=(1-p)(1-q)$ and $H/V=1/a$. As $l\to\infty$, $\delta\to a$ and $C/V=1-1/a$. One may tune $p$ continuously near $a/n$ to attain $\delta=a$ exactly for sufficiently large $n$; the expressions at $(a\pm\eta)/n$ bracket $a$ for every small $\eta>0$, and solutions have $np\to a$. Deterministic padding allows the same fixed pair of active cells at the tested nested resolutions. This proves sharpness of the distribution-free share function, not of the statistical experiment or any particular clock model.

