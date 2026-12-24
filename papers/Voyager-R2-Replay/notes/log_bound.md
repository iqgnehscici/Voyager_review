# An effective exponent for single-direction rigidity

GPT quantitative argument to accompany one_angle.md. At small positive $v=Var(T)/m$ a sufficient uniform bound is
$$Var(J)/m=O([\log(1/v)]^{-1/7}).$$
Here J is the unscaled skew cell. No optimized exponent is claimed. The example in angle_sharp.md rules out only a **linear** modulus.

Let a↓0, put b=a and η=c a³ with c an absolute sufficiently small constant. Then in the persistence estimate the lost mass $C\eta m/b^2$ is ≤a m/2, and the Jensen exponent is ≤C'a^−6. Put δ=exp(−a^−7) so the early interval costs at most O(a)m. The late interval costs O(η)m.

Use the disk centered at 1/2 of radius $(1-\eta)/2$ and bound the sum of the squared suprema of the analytic gradients times the edge rates by $C\eta^{-3}m$. Indeed enlarge the disk to radius $1/2-\eta/4$, use an area-mean estimate on balls of radius η/4 at each point, and apply the spectral estimate on the larger disk. Normalize each nonzero gradient by its supremum and rescale the disk to the unit disk. The real times in the interior interval map to $|z|\le1-\eta$, reflection of time to $-z$.

For such a normalized f and measurable subset E of the interior *time* interval, if $\int_E|f(z(s))|²ds\ge\lambda=a^{11}$ then |E|≥λ and at some point $z_*$ in the interval $|f(z_*)|≥\sqrt\lambda$. Factor out the Blaschke product of zeros with $|\zeta|\le1-\eta/2$. The remaining function still has modulus ≤1 (maximum principle, using limiting radii). At $z_*$ each removed factor has squared modulus
$$1-\frac{(1-|z_*|²)(1-|\zeta|²)}{|1-\bar\zeta z_*|²}\le1-\eta²/8.$$
So $N\le 8\eta^{-2}\log(1/\lambda)$ zeros were removed, with multiplicities. The negative log modulus of the remainder is nonnegative harmonic inside the smaller disk. Comparing once from $z_*$ to the center and then to the other points gives a bound $8\eta^{-2}\log(1/\lambda)$ by Harnack. Discard the times in E for which $-z(s)$ is within $\lambda/[8(N+1)]$ of the real part of any removed zero. At least λ/2 of the measure remains; each factor there has modulus ≥$\lambda/[16(N+1)]$. Consequently
$$\int_E |f(-z(s))|²ds\ge \exp[-C\eta^{-2}\log²(1/a)].$$
Thus edges below the forward threshold cost at most $C\eta^{-3}\lambda m=O(a²)m$. All remaining edges cost at most $4\delta m\exp[C\eta^{-2}\log²(1/a)]$ by the reverse energy inequality. This is o(a)m with the specified parameters.

If $v\le\delta²$ the other terms cost O(δ)m by the first split in one_angle.md. Choose $a=[2/\log(1/v)]^{1/7}$ for small positive v. The v=0 conclusion follows by applying the same estimates for every positive a. As a result the decision in blind_noise.md can use the explicit inequality
$$\hat J² > M[\log(e+1/\hat r)]^{-1/8}$$
instead of the one involving the implicit F. Indeed under steady swaps at $Var T\le r^{1/4}M$ either $E D<r^{1/8}M$ (then $Var J\le C E D$) or $Var T/E D\le r^{1/8}$ with $E D\le20M$ (then use this result). The borderline rates are too slow for a useful nominal finite guarantee. A fixed positive multiplier does not affect consistency.

----GPT
