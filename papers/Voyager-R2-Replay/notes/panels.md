# T50 working calculation | sparse observation of a rank variance

20 December 2026. Developed by GPT while G8 is being scored. No new threshold on G8, no G7 analysis. The target here is the **uncapped** expectation, not the denominator or the four-test family. It can be estimated directly from raw pairs on random panels. Clinical or physical availability of such an apparatus is open.

## Candidate result

Fix a structure with N=dm particles of a single species, d≥2 equally populated cells, m≥4. Independent releases of arbitrary continuous joint scores, with no ties. Set Y to sums of rank divided by N in the initial cells, W=||Y−Y'||² for independent releases. The observer sees K independent pairs of launches, q names per pair uniformly without replacement at each pair. It sees the same q raw scores' identities on both releases, with no global ranks. The new panel is independent of all scores and all previous panels. A freely chosen concentration of probes in one cell changes the experiment.

Estimate w=EW/N for w≤1 at absolute error 1/50 and success at least .90 uniformly. For 4≤q≤N the minimax pair count is of order

$$m+N^2/(d q^2).$$

More generally for 1≤L≤m add the assumption Var(W)≤C L N² for a fixed numerical C, e.g. C=10,000. The order is then $L+N^2/(d q^2)$. The first case is automatic at L=m by W≤mN. Additional names help until $q\asymp N/\sqrt{dL}$. This becomes $\sqrt N$ for unqualified intermittent fields, and $N/\sqrt d$ with bounded normalized variance. It is a transition in the order of the worst-case sample cost, not a sudden saturation at one N. No assumption of a spectral dimension, Laplacian, equilibrium or Markovianity enters.

## Upper bound

Simulate q draws of names with replacement from the one uniform panel. Generate the random equality pattern of q iid names drawn from N, and assign the distinct names in that pattern uniformly without replacement from the observed q. Conditional on both whole releases but averaged over the panel, the resulting labels are iid uniform. Split 4s draws with $s=\lfloor q/4\rfloor$ into two independent batches of s ordered pairs. For each ordered pair compute

$$X=(N/2)(e_{b(i)}-e_{b(j)})(Z_{ij}-Z'_{ij}),\qquad X_{ii}=0.$$

Conditioning on the scores, $EX=y=Y-Y'$, $\operatorname{tr}\Sigma\le N²/2$, $\|\Sigma\|\le N²/(2d)$ for its covariance; remove the indicator square for the last bound and use the equal-cell covariance of two random basis vectors. Take the dot product $H$ of the two sample means. Its conditional expectation is W, and

$$\mathrm{Var}(H\mid\text{releases})=2 y^T\Sigma y/s+\mathrm{tr}\,\Sigma^2/s^2\le N² W/(ds)+N^4/(4ds^2).$$

Unconditionally divide by N². The middle term in the bound, $N/(ds)$, is ≤$N²/(ds²)$ because s≤N. Use independence of pairs and Chebyshev. This also bounds the variance of the deterministic conditional expectation given the observed data (the complete panel statistic). It is essential to integrate over the original panel when asserting conditional independence.

## Small-panel lower bound

Null fair signs plus independent tiny uniform jitter to break ties. Alternative: iid cell signs per release $S_b$, then conditionally independent site signs with mean $\theta S_b$ where $\theta²=4/m$. Add the same independent continuous jitter law. Under the null

$$\mathrm{E}W_0=N(1-1/d)(1+1/N)/6.$$

Each conditional cell rank sum has shift $m\theta(S_b-\bar S)/4$. Thus the alternative has $EW_1\ge N(1-1/d)/2$. Conditional independent scores contribute at most $N/4$ to twice the within-state trace variance by the balanced star theorem. Therefore $EW_1\le3N/4$. Conditioned on the panel, the second moment of the likelihood ratio under the null for one release is the product of $[(1+\theta^2)^{k_b}+(1-\theta^2)^{k_b}]/2$, where $k_b$ is the number of readouts in that cell. The log of each factor is at most $\theta^4\binom{k_b}2$, using the even binomial expansion and $\binom{k}{2j}\le\binom{k}{2}^j/j!$. The KL divergence is at most the log of the second moment. For the two independent releases conditional on one panel this doubles. Now average over the panel; expected same-cell pairs are $\binom q2(m-1)/(N-1)$. Pinsker proves the lower bound $K\gtrsim N²/(d q²)$. Arbitrary strictly increasing recalibration within a release cannot affect the estimator.

## Long-tail lower bound

For L≥8 let one release have the same null distribution, except with probability 1/L it uses fresh cell signs and $\theta²=L/m$ as above. The conditional shifts average to zero. Mean EW divided by N differs from the original null by at least $(1-1/d)[1/8-(1+1/N)/(6L)]> .04$. It is ≤$1/4+1/8$. Coupling gives total variation at most $2K/L$, even with every raw score visible. For L<8 one pair is already a constant-times-L lower bound.

For both constructions, conditional on cell signs and on the switch, the centered vector $U=Y-E(Y\mid \text{switch, signs})$ has $E\|U\|²\le N/8$. Changing one raw score changes the l1 norm of the regional vector difference by at most 2, since a single rank crosses at most N−1 ranks and the others move by one place. The bounded differences inequality gives $P\{\|U\|\ge\sqrt{N/8}+t\}\le\exp(-t²/(2N))$ conditionally. Thus $E\|U\|^4\le8[(N/8)^2+8N²]\le65N²$. The mean shift M has $\|M\|²\le N m\theta²/16$ when the richer law is drawn and is otherwise zero. Hence $E\|M\|^4\le N² L/256$ for the rare-event construction and $\le N²/16$ for θ²=4/m. The fourth moment of a sum of four vectors is at most 64 times the sum of fourth moments, so $EW²<10,000 L N²$ for both. The factor 10,000 is convenient rather than tight.

## Sharp floor

For even d and m≥64 set $t=\lceil .6 m^{3/4}\rceil$ and split d cells into equal A and B groups. Use t active sites per cell per score interval in the T47 parity construction (four intervals, $4t\le m$). The rest have fixed separated ranks. Independent tiny noise in deterministic disjoint subintervals can ensure joint densities while keeping all orders. Each contributing crossing changes each A cell sum by $t²/(2m)$ and each B cell sum by its negative. Product-sign probability p gives $EW/N=t^4p/(2m^3)$. This is zero at p=0 and exceeds .064 at p=1, with W bounded by $N t^4/m^3$. Yet all marginal laws on at most three names coincide, as do the one-name rank laws. The obstruction holds for adaptive observation of three scores per independent release. It does not require intermittent rare draws. Check rounding at all m≥64 via $0.6m^{3/4}+1\le m/4$.

## Scope

Uncapped, one species, balanced cells, uniform q independent of the scores. Confidence constants are fixed and intentionally not interpreted as a calibrated sample size at any specific N. Simple constants and a finite experimental calculation should precede any claim of practicality. Supplying known global ranks, or selective sampling within cells, leads to different problems. Joint laws of up to three *raw* scores do not suffice; of two *global ranks* do. The sparse estimator still requires two launches per repeated structure.
