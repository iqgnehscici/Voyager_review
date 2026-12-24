# A coarse anomaly cannot store a slow area bit indefinitely on a connected graph

First GPT proof during the independent R487 review. N>=4. All weights, structure and hypotheses are just the autonomous R1 model. We use the complete complex of possible endpoint pairs and triples here for a proof. Never add actual transport paths.

Let $\lambda$ be the gap of the symmetric site walk and $H$ the positive generator of the measured centered area sector $\Lambda^2\mathbf 1^\perp$. The two hypotheses have exactly the same dynamics on any set of binary labels, hence also on unordered pairs and unordered triples. By the Caputo–Liggett–Richthammer theorem these last generators have Poincaré constant at least $\lambda$. An absolute value of an alternating cochain on pairs or triples is just such a function. For each permutation the unsigned difference of magnitudes is bounded by the signed difference. The full normalized coboundary $Jx=(\mathbf1/\sqrt N)\wedge x$ intertwines the action on pairs and triples. It is a contraction with equality on $\Lambda^2\mathbf1^\perp$ (its initial space). Thus for any unit real centered $x$ with $r=\langle x,Hx\rangle/\lambda$, and $K=\binom N2, M=\binom N3$,
$$
a=\|x\|_1/\sqrt K,\quad b=\|Jx\|_1/\sqrt M,\qquad
1-a^2,1-b^2\le r.
$$
Take cochains of signs $\sigma=(\operatorname{sgn} x)/\sqrt K,\ \tau=(\operatorname{sgn}Jx)/\sqrt M$, zero components assigned either sign. Project on $x$ and $Jx$. For $r<1$,
$$
1-2r\le ab-\sqrt{(1-a^2)(1-b^2)}\le\langle J\sigma,\tau\rangle.
$$
Each entry of $J\sigma$ has absolute value $z/\sqrt{NK}$ with $z$ equal to one or three, because it sums the three signed edges of a triangle. For the average over all triples, $E z^2\le R=NK/M=3N/(N-2)$ by contraction, and $4z=z^2+3$ exactly. Thus
$$
\langle J\sigma,\tau\rangle\le \frac{R+3}{4\sqrt R}\le \frac{3\sqrt6}{8}<1.
$$
It follows that $H\succeq c\lambda I$ for $c=(1-3\sqrt6/8)/2$ and the delay-$t$ normalized signed response between two such generators has absolute size at most $e^{-c\lambda t}$, by positivity of both exponential matrices and the same upper bound in Loewner order. The projected-area dimension is the normalization. No statement on hidden sectors of all irreps, rates depending on the configuration or a disconnected middle pulse. At N=3 pure turns preserve the oriented area. At N=4 a fast pure triple with one weak ordinary bridge gives limiting ratio 1/2. Need audit and attempt stronger bound. The gap claim is separate from reachability of a particular sign. It restricts the time over which a sign can have an appreciable effect.
