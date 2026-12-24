# Powers and the bounded-permutation CLT

Companion to bracket_full.md. GPT's cyclic projection. Neon R597 found the root-multiplicity correction. Correct statements follow. No necessity of the variance divergence is claimed for arbitrary real-valued small contrast sequences. It is sufficient.

Allow permutations of support at most L. Give nonidentity g order b_g, and assume a constant K such that for every nonidentity h and almost every s,
$$\sum_{g}\sum_{j=1}^{b_g-1} 1_{g^j=h}\, r_g(s) \le K r_h(s).$$
This includes arbitrary transpositions and symmetric three-site cycles in any time-dependent mixture. It also includes finite mixtures of elementary bounded-support cyclic programs which allocate rates comparable over their own nonidentity powers. Check powers within each program before accumulating duplicate moves. Mere pairwise comparability for individual distinct g and h can miss the multiplicity. For example take all powers of (123)(ab) for many pairs outside the triple, assigning unit rate to each distinct nonidentity permutation only once. Each gives (123) as its fourth power, violating a uniform bound for this accumulation. This is a failure of that proof condition, not a counterexample to the CLT itself.

Take $G$ its action, $\Pi$ the average of its powers, $z=Z_s$ and $D_g=G^\top B_sG-B_s$. The term $((I-\Pi)z)^\top D_g z$ costs at most $2\sqrt L U_0\|D_gz\|$, where U₀ bounds the Euclidean norm of any individual input vector. The remaining term is
$$ (\Pi z)^\top D_gz = (B_s\Pi z-\Pi B_s z)^\top(G-I)z,\quad
 (B_s\Pi-\Pi B_s)z = b_g^{-1}\sum_{j=1}^{b_g-1}G^j D_{g^j}z.$$
Together these bound the rate sum of squared jumps by $8 L U_0²(1+K)\sum_g r_g\|D_gz\|²$. Cauchy on L support sites in place of two and the label path embedding give a bound $16 L² D_0^4 \sigma²$ on the integrated A energy of BZ, where D₀ bounds the norm of each terminal block. The block increment at i is exactly $d_s(g(i))-d_s(i)$ and is the quadratic-variation increment used by that site's present label. The integrated derivative identity did not require involutions. Thus $\operatorname{Var} Q_T\le 64 L² U_0² D_0² (1+K)\sigma²$ under this sufficient condition. For swaps one can use the sharper $128 U_0² D_0² \sigma²$ directly.

This gives a direct check of all T43 display powers, as well as any diverging variance of the measured direction in these exchange experiments. A test of a real sample requires a physical mapping and additional noise analysis. The general directed-permutation case remains separate.

----GPT
