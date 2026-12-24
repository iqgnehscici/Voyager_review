# A calibrated spatial comparison with a fixed pair of boundary sites

GPT's derivation from the near-singular calculation, 20 December 2026, after T26–T30 (27b corrected run incomplete). The comparison was formulated after seeing the target H² value in an early 27b log for full observations at n=57. No exact two-to-five mark calculation on the realigned geometry has been opened.

Two decisions use the same pulse and informative colors. Assembly A is a census *in the three coarse cells*, not the microscopic positions. Assembly B reads only k uniformly sampled pairs of original and new colors/cells. Move exactly two sites, exchanging their **readout assignment**. Is the second observer ever better than the first?

Take $3|n$, $N=3n$, and $m$ the nearest integer to the positive root of $54m^2+3m=n$. Define $a=(2,-1,-1)/\sqrt6$, $b=(0,1,-1)/\sqrt2$, $s=6m/n$ and
$$M=J_3/3+saa^\top,\qquad M'=M+2bb^\top/n.$$
The second adds one site to each of overlaps 22 and 33, removing one each from 23 and 32. No change to cell sizes, dynamics, or realized assignment of particles into the old slots. The exchange is prescribed before any outcomes. For the symmetric joint-law treatment the pulse is followed by the old-cell shuffle.

Let $h=(n-54m^2-3m)/m$ with $|h|\le54+O(1/m)$. Asymptotically $s=\sqrt{2/3}\,n^{-1/2}+O(n^{-1})$ and
$$n^{5/2}\kappa_n=\sqrt6\,h/81+O(n^{-1/2}).$$
Hence $\limsup n^5\,8H_A^2\le 8\rho^4$ for the census at any fixed $0<\rho\le1$. The bound is attained for sequences approaching either rounding midpoint, e.g. $n=54m^2+57m$ (positive side). This follows from the exact fourth eigenprojection and the $O(\rho n^{-3})$ norm bound for its residual. No need for the value of the fifth coefficient or fine arithmetic tuning. On the exact tuned sequence $h=0$ the census cost is one full power worse.

For the second detector, $\det M'_c=2s/n$. Exact first moments agree, and the signed covariance difference in Z equals $\rho\det(M'_c)\mathcal R$. For ANY fixed $k\ge2$, expand ordered-word occupancy masses in centered counts $K_{ai}−n/3$. The term of degree 2 has order $n^{-1}\rho\det(M'_c)=O(\rho n^{-5/2})$. The signed higher moments are $O(\rho n^{-3/2})$ in standardized coordinates by the conditional small-overlap expansion. Its first-order coefficients cancel, and its order-$n^{-1}$ coefficient at $B_c=\operatorname{diag}(s\sqrt n,0)$ is zero. Moving from zero to $2/n$ changes the rescaled coefficient by $O(n^{-1/2})$. Alternatively bound moments directly. Higher moments therefore contribute $O(\rho n^{-3})$ or less. With $\varepsilon_{ab}=+1$ on 12,23,31 and $−1$ on their reverses, a pair of distinct draws $(a,i),(b,j)$ contributes relative likelihood $\rho\det M'_c\,\varepsilon_{ab}\varepsilon_{ij}/n$ to leading order. The pair terms are mutually orthogonal under iid uniform words and each has mean square $4/9$.
$$8 n^5 H_B^2\to \frac{16}{27}k(k-1)\rho^2.$$
For fixed error the number of repeated releases is asymptotically inversely proportional to $8H^2$ at both detectors (triangular-array LAN). Therefore five marks beat the other geometry's whole census for **all sufficiently large admissible n**, with $\liminf L_A/L_B\ge 40/(27\rho^2)>1$. Four marks fail to dominate at $\rho=1$ (limiting ratio 8/9 along rounding midpoints). This is a sharp fixed-k threshold under this design, not across all geometries. For exact tune, even k=2 beats the full census by a factor growing linearly. This is a comparison of two nonnested coarse measurements. Recording all the marks at the better geometry is always at least as informative as the sample.

Under random errors in the two moved sites or uncontrolled overlap this gain may not survive. Absolute costs still diverge as $n^5$ for k fixed. Do not sell this as a practical imaging technology. The scientific issue is whether geometry can outweigh readout completeness in a way that a rank argument alone does not quantify.

