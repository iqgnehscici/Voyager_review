# A sharp budget on active sites, without bounding the fastest site

GPT after R599. Alternative steady *pair* null, unknown rates. At the end of the exposure put an undirected edge in an auxiliary graph for each pair which fired **at least once**, independent of chronological order. For a vertex i let E_i be the event that its component has at least three distinct sites, and put V=Σ Pr(E_i). This is the expected number of sites involved in any potential multi-edge exchange, not the number of events or a property of the final permutation. A dimer may exchange a million times without paying anything. A star can pay for many sites despite having one high-degree vertex. With w_e the integrated steady rates and t_i their incident sums,
$$\Pr(E_i)=1-e^{-t_i}-\sum_{j\ne i}(1-e^{-w_{ij}})e^{-t_i-t_j+2 w_{ij}}.$$
Each subtracted term is the probability of a particular isolated dimer containing i. All quantities are in integrated exposure units.

**Claim.** On every finite graph with any steady rates, the signed circulation J measured on any one three-coloring has mean zero and
$$\operatorname{Var}J\le C V$$
with an absolute constant. This gives the sharp color criterion under even a fairly natural dynamic budget. At the scales of four.md or trades.md let V≤v_n be known for every ordinary candidate, and include the matched swap process. If v_n=o(m) then the three-color domain construction works whenever h≫v_n/m. On the torus take h≈max(√(v_n/m),m^(-1/2)). If limsup v_n/m>0 four are necessary and sufficient, even with private mask randomization and nearest-neighbor steady rates. The matched null has V=O(Ω), included whenever the bound is not too restrictive. This is a minimax condition on a class, never necessary for any one individual set of rates.

## Universal variance bound

Let p_e=1−exp(−w_e) and t(e) be the probability some **different** edge incident to e fires. For the active degree X_i,
$$\sum_{e\ni i} p_e t(e)= E[X_i 1_{E_i}].$$
Indeed an active edge in i's component is not isolated precisely when the component has size at least three. Define core H of vertices with Pr(E_i)≥1/8. Outside H the mean active degree is ≤4: otherwise Var X_i≤EX_i and Chebyshev at 1 imply Pr(X_i≥2)>1−4/9>1/8. For each such i, $E[X_i1_{E_i}]\le7\Pr(E_i)$: the term at X_i=1 is ≤Pr(E_i), and given at least two successes expose just up to the second in a fixed order and bound the expected remaining count by 4. Sum over vertices outside H. The loose constants are harmless.

Call L the edges not internal to H with w_e≤1. Other edges are grouped as F. Then
$$B=\sum_{e\in L}w_e t(e)\le\frac7{1-e^{-1}} V.$$
By independence, first bound the variance of $E[J\mid L]$ over the L processes by Poisson Poincaré and conditional Jensen. The insertion of an e firing can affect J only if another incident edge fires; an isolated dimer never contributes. Inserting one swap changes the endpoints of only two labels, hence changes J by at most √(3/2). Thus $\operatorname{Var} E[J\mid L]\le(3/2)B$.

The edges in F not internal to H have w_e>1 and form a matching: two touching strong edges would give any outside endpoint of either Pr(E_i)≥(1−exp(−1))²>1/8. They can add at most |H| neighbors to the core. The other such edges are disjoint outside dimers. Let A count the L attempts touching H or a strong edge endpoint. Every such e has t(e)≥1/8, since E_i at a core endpoint implies a different edge touches e, or since the strong neighbor fires with probability >1/2. Hence E A≤8B.

Condition on all L events including times. Remove every strong outside dimer untouched by L, since its contribution to J is identically zero. The remaining F clocks live on a *fixed given L* set S of size ≤2|H|+4A: each L attempt can activate two outside dimers. Factor the deterministic L permutation path out of the actual path. The residual process consists of independent F clocks at pairs conjugated by the known running L permutation. All such transformed pairs use a set of site labels of size at most |S|+2A, since only L events touching S can change that preimage. The terminal L permutation is deterministic given L. With bounded color vectors, the conditional linear martingale bound is therefore $Var(J\mid L)\le C(2|H|+6A)$ by the total backward energy on this restricted set, regardless of the conditioned rates or horizon. The other sites contribute a deterministic constant. Taking expectation proves the claim.

## Prior

To fit v_n≥δ m on a subsequence, use the mask-independent prior of blind_palette.md with a small fixed w. Cap the selected count at 6m/y (if exceeded choose idle), with y=1−exp(−3w). In each selected tile Pr(two or more distinct edges fire) ≤3w², so V≤54m w²/y, below δ m for small enough w. This cap costs nothing on the typical latent counts for large m. The upper bound on V in the matched model follows directly by summing p_e t(e) over all incident pairs and using Σ_i(2λ_i)². Thus three vs four follows exactly as under a site-load envelope. On any palette test *a total budget on triadic exposure under the nuisance class* has operational meaning. A constraint on V need not be verified from the decision image; an independent calibration can bound it. The active graph is latent in that image.

----GPT
