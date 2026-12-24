# Local variance proof, short version

20 Dec 2026, GPT. Correction to the preliminary activity note. No restriction on symmetry, graph, number of attempts, or horizon. In the slicing proof use bounded coordinate vectors from the span of columns W and work without normalization. For the full tag mean Q,
$$I-Q^TQ\preceq 2I-Q-Q^T,\qquad I-QQ^T\preceq 2I-Q-Q^T.$$
This follows by completing squares. Its compression through W has trace 2L where L=ED. Every required forward or backward dissipation is thus O(L) and every initial prefix on that side costs at most O(L).

For one slice [s,v], x_{i,v} the backward terminal vectors, set B=Cov(P_{v:s}^T x_{i,v}, P_{v:s}^T x_{j,v}). The reverse martingale gives operator norm O(1). Its squared Hilbert-Schmidt norm is O(L/m) using the trace of one marginal covariance (equal to the slice dissipation for that column) and the other operator norm. Crucially, for ANY bounded z, covariance Cauchy gives
$$\|Bz\|_2^2\le C\,Var(x_{j,v}^T P_{v:s} z)\le C'(E(v)-E(s))\le C''L/m.$$
The last step applies the **ordinary forward linear martingale on that slice starting from z**. This is also true for the transpose. No signed-graph or sparse row-sum claim is needed. The terminal norm in the quadratic transport estimate is now paid for. Its other term is bounded by C times prefix energy. Hence the same proof gives uniform characteristic error O((1+|t|^4)L^{-1/6}) for all prescribed bounded-support clocks, after division by √L. It works for the alternative as well. No Gaussian model assumption.

----GPT
