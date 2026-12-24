# When the number of regions grows

R465. GPT derivation, extending the proposed two-cell result independently of the molecular data. This version has no restriction on the number or relative volumes of the cells in the upper bound. It controls the hiding of a **bounded-versus-divergent** ratio. It does not give the same additive estimate for the original distance on every partition. No biometric or physical data are used.

## A tensor polynomial of bounded total degree

For sizes $n_b$ set $L^2=\sum_b n_b^2$, $m=L^2/k$ (the average size of the cell containing a uniformly chosen particle) and $s=E S>0$. Normalize $x=(Y-Y')/L$. Then $\|x\|\le1$. Put $A=\|x_+\|^2$, $B=\|x_-\|^2$, $R=A+B$. Consider the matrix
$$
 U(x)=x_+\otimes x_-/\sqrt R,\qquad U(0)=0.
$$
Its Frobenius norm squared is $AB/(A+B)$, between half and all of $\min(A,B)$. Thus with $\eta=L^2 E\|U\|_F^2/s$,
$$ \delta/2\le\eta\le\delta $$
at this partition. Every global and singleton endpoint of the scale comparison retains its earlier bounds. We do not use $\eta$ for the molecular estimates.

Here is the useful point about the absolute-value polynomial. Set
$$
 a_j(t)=\frac4\pi\sum_{\ell=1}^j\frac{1-\cos(2\ell\arcsin t)}{4\ell^2-1}.
$$
It is the even degree $2j$ truncation with its value at zero subtracted. Each term is nonnegative and the infinite sum is $|t|$. Hence $0\le a_j(t)\le|t|$ and $|t|-a_j(t)\le e_j=4/[\pi(2j+1)]$. Define $v_b=n_b/L$ and
$$
 p_{\pm,b}=\{v_b a_j(x_b/v_b)\pm x_b\}/2,\qquad h(R)=a_j(\sqrt R)/R.
$$
Empty cells are dropped. The last quotient extends as a polynomial at zero, of degree $j-1$. Note that the approximating parts may be negative. Nevertheless $|p_{\pm,b}|\le|x_b|$ and $\|p_\pm-x_\pm\|\le e_j/2$ since $\sum v_b^2=1$. With $Q=h(R)p_+\otimes p_-$,
$$
 \|Q-U\|_F\le h(R)\sqrt R\, e_j
  + \frac{|\sqrt R-a_j(\sqrt R)|}{R}\sqrt{AB}\le 3e_j/2 .
$$
At zero both sides of the approximation vanish. Its degree is at most $6j-2$. For $r\ge8$ take $j=\lfloor(r+4)/12\rfloor$. Then $E\|Q\|_F^2$ is identical under any two laws matching all r-tag histories, since $12j-4\le r$ and the two launches are independent. For $r<8$ use $Q=0$ and a larger absolute constant. Comparing norms yields
$$
 |\sqrt{\eta_X}-\sqrt{\eta_O}|\le 3e_j L/\sqrt{s},
 \qquad \sqrt{\delta_X}\le\sqrt{2\delta_O}+3\sqrt2\,e_j L/\sqrt{s}.
$$
No independence between particles or cells is used. The constant is independent of their number. Multiple starts pool by using the average of $L^2$ and the average of $s$ at the same resolution. For a family of resolutions take the maximum of the size term. If $s\ge c k$ and $\delta_O$ stays bounded, the other ratio cannot diverge once $r\gtrsim\sqrt m$. The additive result for $\sqrt{\eta}$ with a vanishing right hand side should not be quoted as additive control of $\sqrt{\delta}$, except via the separate two-cell or fixed-dimensional argument. No exact partition-specific claim at $r=c_0\sqrt m$ or for stable recovery from noisy moments follows.

## Matching examples including unequal cells

For $k\ge4$ let $\max_b n_b^2\le(1-\gamma)L^2$ for fixed $\gamma>0$. Sort sizes nonincreasingly and put odd-indexed cells on side A and even-indexed cells on side B. Both the size sum and the squared-size sum on A exceed or equal those on B. Their differences are at most $n_1$ and $n_1^2$, respectively, by the alternating series bound. Thus $k_B\ge (1-\sqrt{1-\gamma})k/2$ and $L_B^2\ge\gamma L^2/2$.

Use all $k_B$ homes on B and just $k_B$ homes on A. Fill the largest cells on A first. The active count vector on A majorizes $(k_B/k_A)(n_b)_{b\in A}$ since its first h counts sum to the smaller of the available capacity there and $k_B$. Its squared norm is at least $(k_B/k_A)^2 L_A^2$ by convexity. Consequently both sums of **squared active occupancies** are at least $c_\gamma L^2$ for $c_\gamma>0$.

Use the two-stage ladder with k marked homes, assigning each active A home to the reflection partner of an active B home. A cycle reflection has no fixed sites if k is even (use a bond axis) and one if k is odd. Unused pairs and any fixed site are neutral with vertical probability $3/4$. These extra sites undergo the same independent horizontal stirring and contribute to the observed counts. The reflection sends one orientation to the other, leaving the global movie invariant after the simultaneous relabeling. The unmatched neutral rates have no sign dependence. The midpoint sine argument is unchanged. Use $M=2r+1$, $F=\lfloor r/2\rfloor+1$ and the envelope of [the tag note](tag_boundary.md) with L replaced by F, so $2(F-1)+r<M$ and central mass $\ge1/4$. The horizontal time giving self probability $d_H=2/3$ still exists. Then $s=k/2$ and every top coordinate at O has an ordered conditional mean (including neutral coordinates). The O correlation cap is bounded, also for other partitions. In X, two independent launches have central and opposed orientations with probability at least $1/32$. At these latent states the squared distance between their mean changes and order is at least $d_H^2(\Delta b)^2 c_\gamma L^2$. The conditional-noise bound of [the tag note](tag_boundary.md) gives
$$
 \sqrt{\delta_X}\ge c'_\gamma\,\sqrt m/r-\sqrt\kappa .
$$
For B equal equal-sized cells with B even one may simply take half the cells on each side and no neutral sites. This also shows matching growth for $\sqrt\eta$ whenever $r=o(\sqrt m)$. The lower example chooses a graph and assignments to realize the given occupancies. It is not a claim on every prescribed graph. If one cell dominates the squared mass, the universal upper bound remains valid but need not be sharp. One cell never shows disagreement.

**Timing.** This is theory developed during merging, after the original empirical tables. It has no role in choosing the cells, lags or cohorts. No collision-rate claim for the uniform prior is made for these weights.

