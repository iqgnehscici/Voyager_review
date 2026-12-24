# T50 general calculation | arbitrary cell counts, score-adaptive masks, error δ

After R627, GPT independent derivation. N particles, one species, arbitrary known partition. The observations are raw scores, up to q names per launch, two iid launches per pair. Every launch is a new independent configuration of scores at the same fixed starting structure. Ranks use initial names to break ties. Let p be the vector of counts/N, e_b coordinate vectors, P=diag(p)−pp^T. Set
$$H=N\,\mathrm{tr}P^2,\quad r_b=Np_b(1-p_b),\quad h=\sum_b r_b^2/N.$$
Then $h\le H\le 2h$ by the nonnegative off-diagonal squares, each row's sum of off-diagonal squares bounded by its squared diagonal. This is the same regional Gram as the star theorem (scaled). Goal $w=EW/N$ to additive $0<\delta\le.02$ with .9 confidence uniformly over laws with $w\le1$. Assume $H\ge8$ and $4\le q\le N$. For independent uniform q-subsets, same panel in each pair, versus any adaptive readout of individual names, the minimax numbers of pairs are respectively
$$K_U\asymp\delta^{-2}(H+NH/q^2),\qquad K_A\asymp\delta^{-2}(H+H^2/q^2).$$
Both rates count launches divided by two. A nonadaptive stratified design reaches the second order.

## Upper bounds

Same iid comparison product W estimator as in panels.md conditional on both releases. $X=(N/2)(e_b-e_c)d_{ij}$ where i and j drawn independently with replacement. Its covariance $\Sigma\preceq (N²/2)P$ hence $\mathrm{tr}\Sigma²\le N³ H/4$, $\|\Sigma\|\le N\sqrt{NH}/2$. The conditional variance divided by N² is bounded by $W\sqrt{NH}/(Ns)+ NH/(4s²)$ using $s=\lfloor q/4\rfloor$. Since $|y_b|\le r_b$ only outside comparisons can change the cell rank sum. Consequently $W\le Nh$, so $\mathrm{Var}(W/N)\le h$ over whole launch pairs.

Select one focal cell b with probability $\pi_b=r_b²/(Nh)$, then sample each comparison with i uniform in b, j uniform outside it; $X=r_b d_{ij}$ has mean $y_b$ and variance ≤$r_b²$. Normalize the product of means by $N\pi_b$. Averaged over b and releases, the three second moment terms are at most $hw,2hw/s,h²/s²$ respectively. For both designs average pairs and use Chebyshev. The same occupancy construction assigned to distinct readouts, separately inside/outside for the second design, is possible. Condition on the observed panel for the Horvitz–Thompson estimator with no larger variance.

## Alternative for a general partition

Inside each member of a specified disjoint family of sets of sites A_g draw a fresh hidden fair sign S_g per launch. Site bits X_i=±1 are conditionally independent with mean $\sqrt\rho\, S_g$ on A_g and zero elsewhere. Add independent small continuous jitter about the sign. Define $f_i=e_{b(i)}-p$. Let $\mathcal C$ be the ordered distinct pairs that share a sign. The mean sum of ranks in each cell is unchanged by symmetry. Under independent fair bits $w_0=(1-\|p\|²)(1+1/N)/6$. The exact increase is
\[
 w_\rho-w_0=\rho\left[
 \frac1{8N}\sum_{(i,j)\in\mathcal C} f_i^T f_j+
 \frac{(3N+2)|\mathcal C|-(N+2)|\mathcal C_{\rm same}|-2\sum_{(i,j)\in\mathcal C} n_{b(i)}}{24N^3}
 \right].
\]
Indeed conditional mean shift given bits is $\sum_i X_i f_i/4$. Conditional twice the trace variance divided by N is $\sum_{\pm}(M_\pm+1)(M_\pm²-\sum_b M_{b\pm}²)/(6N³)$ by uniform random ordering inside the bit classes, with $M_{b\pm}$ and $M_\pm$ their counts. Substitute $M_\pm=(N\pm\sum_i X_i)/2$ and similarly in each cell. The second term is between 0 and 1/6. The first sum adds squared norms $\|\sum_{i\in A_g} f_i\|²$ then subtracts a diagonal at most $N(1-\|p\|²)\le N$.

If max p≤1/2 use one sign per cell. The positive sum of squared norms is $N H$, and $|\mathcal C|/N²\le\sum p_b²\le4H/N$. Otherwise use a single sign for the entire complement of the largest cell with share a>1/2, and use fair independent bits in the largest cell. With u the remaining weights (sum r=1−a), the positive sum is $N²a²(r²+\|u\|²)$. This is ≤NH and ≥NH/4: the squared block norms in P give $H/N=a²r²+2a²\|u\|²+\mathrm{tr}(\mathrm{diag}(u)-uu^T)^2\le a²r²+(2a²+1)\|u\|²$, and $\|u\|²\le r²$. Also $|\mathcal C|/N²\le r²\le4H/N$. Hence in both cases
$$ H/64\le (w_\rho-w_0)/\rho\le .15H.$$

## Readout and intermittency lower bounds

For the partial-panel cost take $\rho=144\delta/H$, giving a gap at least $2.25\delta$, still with $w\le1$. Under a fixed panel with k_g names from sign g, the alternative-to-null KL is at most $\rho²\sum_g\binom{k_g}2$ by the log second moment argument. Under uniform masks the expected sum is at most $4q² H/N$ by the bound on $|\mathcal C|$. Pinsker gives $K_U\gtrsim NH/(q²\delta²)$.

For arbitrary sequential probes the posterior mean $a_g$ of each sign across already revealed names is a martingale. A fresh site from group g has bit mean $\sqrt\rho\, a_g$ and predictive KL at most $\rho a_g²$ against fair bits. Conditional expected squared increment of $a_g$ is $\rho(1-a_g²)^2/(1-\rho a_g²)\le\rho$. All other posterior means are unchanged. Hence the expected sum of their squares after j new site observations is at most $j\rho$, even with adaptive names. One launch costs KL at most $q(q-1)\rho²/2$, proving $K_A\gtrsim H²/(q²\delta²)$. Re-reads give no information. If launches are interleaved, index updates by within-launch read number and count charge for omitted reads as zero; posterior updates factor across launches.

Finally activate the $\rho=1$ alternative independently per launch at probability $1/H$ versus $(1+144\delta)/H$. The means of the two centered vectors agree. Thus the target increment is linear in mixture probability, exceeds $2\delta$, and $w\le w_0+.15(1+144\delta)<1$. KL per whole launch by data processing is at most $(144\delta)^2/(H-1)$, giving the lower bound $K\gtrsim H/\delta²$ even at full readout.

## Range and simple checks

At even d with balanced cells m≥64, use t=ceil(.6 m^.75) as in panels.md for the q≤3 impossibility. For balanced cells $H=m(1-1/d)$, the normalized mean increment under signs on cells is $\rho (1-1/d)(m-1)(1/8+1/(12N))$. One readout per cell cannot detect it. Concentrating reads while retaining external reference names changes the spatial information cost by order d below $\sqrt{m}$, in this task. There is no assertion that every system gains this precise factor. The cap w≤1 and H≥8 can be changed with constants. They do not prescribe typicality of any archived state.
