# The resolution of separately observed tagged particles

GPT proposal during the joint merge, R463. Independent of the molecular results. This extension concerns the population, with exact marginal laws. It has no dependence on the number of releases, camera noise, mixing exponents or spectral dimension. No change of the experimental family or opening of further molecular data.

## Upper bound

Let two laws P and Q agree on every joint history of at most r named tags. We require only endpoint marginals of their binary indicators. Take two independent launches with k tags, a prescribed bipartition of sizes n1,n2 and X the two differences in cell counts. Write s=E S>0, the same under both laws by one-site matching. The relevant square root is

$$ f(X)=(|X_1|+|X_2|-|X_1+X_2|)/2=\sqrt D. $$

For J=floor(r/4), truncate the cosine expansion of $|\cos\theta|$ at $2J$. The resulting polynomial is
$$p_J(x)=2/\pi+(4/\pi)\sum_{j=1}^J(-1)^{j-1}T_{2j}(x)/(4j^2-1).$$
The omitted sum is at most $e_J=2/[\pi(2J+1)]$ by telescoping. Approximate each absolute value of a variable bounded by a by $a p_J(x/a)$, omitting empty cells. In f this makes an error at most $k e_J$. The approximant q has degree at most 2J. Its squared expectation agrees since $q^2$ involves at most $4J\le r$ tags and the launches are independent. Comparing the two $L^2$ norms gives
$$|\sqrt{\delta_P}-\sqrt{\delta_Q}|\le 2k e_J/\sqrt s.$$
This upper bound needs no global data. It also yields a reconstruction interval around $\sqrt{E q^2/s}$. It does not guarantee statistical stability from finite samples of the moments. With multiple starts replace s by its average, requiring agreement at each start.

## A matching family with maximal individual noise

Keep the connected two-stage ladder in [ladder.md](ladder.md). Put $k=2n, n\ge2, M=4r+1, L=r+1$ and use the same adjacent intervals, orientations and gates. Replace the uniform weights with
$$ w_j=\frac{1}{M L}\left|\sum_{\ell=0}^{L-1} e^{2{\rm i}\ell(\theta_j-\pi/2)}\right|^2,\qquad \theta_j=(j+1/2)\pi/M.$$
These masses are nonnegative and sum to one by the geometric series. They are symmetric about $\pi/2$. The central mass $w_{2r}=L/M\ge1/4$. The envelope $Mw_j$ is a polynomial of degree $2r$ in $\cos\theta_j$. Multiplying the sign-odd polynomial for r tagged gate histories by this envelope gives $\sigma\sin\theta_j$ times a polynomial of degree $\le3r-1$ in $\cos\theta_j$. The sine modes through $3r<M$ are still orthogonal to the alternating signs. Thus every r-tag joint path law and the entire separately acquired global movie still match exactly.

Choose the duration t of the horizontal stage to give one-site return probability $d_H=2/3$. For a cycle with $2n\ge4$, the continuous-time walk with unit rates in both directions is off-site at time 1 with probability at least $3e^{-2}>1/3$, by exactly one jump or precisely two jumps in one direction. Thus a duration between $\frac12\log(3/2)$ and 1 exists, and strict decay of the nonconstant Fourier modes ensures uniqueness. Symmetry and one-tag matching give marginal self probability $3d_H/4=1/2$ in both models. Hence $s=k/2=n$, the maximum possible for binary records. The comparison also works at fixed t, with constants depending on t and s/k bounded away from zero.

Let $X_0$ be the difference of cell means conditional on the two levels and signs. Conditional variance of the two-cell vector summed over the cells is at most $\kappa\sum_i p_i(1-p_i)$ with $\kappa\le16/(5d_H)$ by the exchange bound, in either experiment. Conditional on these states means direct conditioning on J and sign, not on the realized vertical rates. Orthogonality of the independent noise in two launches, the variance decomposition and the Lipschitz property of distance give
$$\left|\sqrt\delta-\sqrt{E D(X_0)/s}\right|\le\sqrt{\kappa}.$$
In O, $D(X_0)=0$. In X only the same level with opposite signs contributes. Thus
$$E D(X_0)=\tfrac12 n^2 d_H^2\sum_j w_j^2(b_{j+1}-b_j)^2.$$
At the center $\Delta b=\frac14\sin(\pi/(2M))\ge1/(4M)$. This gives
$$\sqrt{\delta_X}-\sqrt{\delta_O}\ge \frac{d_H\sqrt n}{16\sqrt 2 M}-2\sqrt\kappa.$$
Hence the largest possible discrepancy of the root ratios has order $\sqrt{k}/r$ along $r=o(\sqrt{k})$, even with a matching separately observed total movie. In this regime O has an ordered bounded-correlation representation while every ordered representation of X leaves a net covariance share tending to one. For $r\gtrsim\sqrt k$, matching r-tag laws and $s\gtrsim k$ exclude a divergent ratio paired with a bounded one. For $r\gg\sqrt k$ the discrepancies of the **roots** go to zero. At constant multiples the displayed argument does not characterize optimal constants. The statement concerns the information in exact marginal laws, not a claim that each finite experiment needs exactly $\sqrt k$ simultaneously measured paths. The sparse synchronized test and the earlier uniform-level comparator have different observation models and priors.

## The design choice matters

With uniform masses $1/M$, $M=r+1$, the sum of squared gaps weighted by squared masses equals $\sin^2(\pi/(2M))/(32M)$ for $M\ge2$. Thus the noiseless squared ratio in X is $n d_H^2\sin^2(\pi/(2M))/(256M\bar p(1-\bar p))$, $\bar p=3d_H/4$. That uniform family hides divergence only through $r=o(n^{1/3})$. Concentrating mass without breaking exact cancellation is essential for the sharper result. Collision bounds in [ladder.md](ladder.md) are for the uniform family alone.

Written as a theory note prior to inspecting Neon's R463 derivation. No registration or human review.

