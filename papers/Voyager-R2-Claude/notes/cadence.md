# Window experiment, release cost and camera limits

Internal derivation after R409–411. See echo.md for setup. On success use the known order on 023, with jumps only in the middle. Swap rates w,w,νw on 02,03,23. Replace ρw on each by ρw in each orientation. Assume 0<ρ≤min(1,ν). Clock τ=2∫w. For the simple comparison fix ν=1, unless stated otherwise. A fixed positive fraction of trials prepares successfully. Use the color at site 0, and reveal a final parity sign on a random subset of trials. Choose readout bond 12 or 13 at equal probability, with equal net transfer p>0. On a non-neutral at site 1 the sign is known. Keep half these events when 0 is neutral. The probability of a sign is p/2 for **every** terminal order. This uses no knowledge of p. Failure need not be discarded in an optimal decoder. Use reveals for lower bounds on information and exact state for upper bounds. Thus fixed flank costs only change constants. An asymmetric readout must be modeled. Preparation with known order can use one bond 12.

## Conditional experiment

Continuous center record. J~Pois(τ) changes at 0. At each jump either new color is equally likely and the conditional relative sign multiplier has mean r=2ρ−1. Silent swaps of 23 have sign expectation exp[−(ν−ρ)τ]. Given every color reading the alternative bias is a_J=exp[−(ν−ρ)τ]r^J and null bias b_J=exp(−ντ)(−1)^J. Given the final visible color and parity the whole order is fixed. Single-shot center movie TV M=E|a_J−b_J|/2. End-only parity TV E=(exp[−(ν+2−3ρ)τ]−exp[−(ν+2)τ])/2 (for endpoint order alone, the difference lies in the sign sector). At ν=1 and fixed ρ∈(0,1), M is asymptotic to
- exp(−τ)/2 for ρ<2/3,
- exp(−τ) for ρ=2/3,
- exp[−3(1−ρ)τ]/2 for ρ>2/3.

Proof: E|a_J|=exp[−(ν+ρ)τ] below 1/2 and exp[−(ν+2−3ρ)τ] above. At 2/3 the competing norms are equal. The two absolute masses after normalization are Poisson with means τ/3 and τ, whose overlap tends to zero by concentration. R1 has sign-filter formulas for related three-site walks. The scheduling and many-release conclusions need independent prior-art review.

## Repetitions

Take H²=1−affinity. Conditional Bernoulli biases tending uniformly to 0 give H²=(1/8+o(1)) E[(a−b)²], uniformly over any coarsening of the central movie. For orders alone the null tends to uniform on S3. For the full ideal experiment at ν=1, fixed 0<ρ<1,
$$S_\infty=e^{-2(1-\rho)(1+2\rho)\tau}+e^{-2\tau}-2e^{-(2+\rho)\tau}.$$
For ν≠1 multiply by exp[−2(ν−1)τ]. Affinities multiply for independent releases, TV is bracketed by 1−affinity and sqrt(1−affinity²), so fixed equal-prior target error in (0,1/2) costs Θ(1/S) releases for fixed flank budgets. Constants differ between a sign oracle and a realizable readout. Also, if the initial order does not contain all three on 023, the two hypotheses have identical laws. End-only cost exponent at ν=1 is 6(1−ρ). Movie cost exponent is min[2,2(1−ρ)(1+2ρ)]. Every partial substitution profits exponentially even above the 2/3 single-release threshold. When ρ=1, S∞→1 with bounded cost and a different Hellinger constant. ρ=0 is identical laws.

## Frame schedules

Include known initial order, each chosen time and the final center time. Let δ>0 denote one interval in visible clock. Write d=exp(−3δ/2), x=exp[−3(1−ρ)δ], x0=d². Given same vs changed visible color, probabilities (1+2d)/3 and 2(1−d)/3, the sign multipliers are (x+2d)/(1+2d), (x−d)/(1−d). Derive by conditioning Poisson jumps, using diagonal return probability [1+2(−1/2)^J]/3. For ν≠1 both multipliers gain exp[−(ν−1)δ]. The signed and ordinary observable kernels compose by ordinary matrix products under frame deletion. For ν=1 the one-step product moment is R(x,y)=xy+c(1−x)(1−y) with c=2d²/[(1+2d)(1−d)]. For a deterministic m-interval partition,
$$S_m=\prod R(x,x)+\prod R(x_0,x_0)-2\prod R(x,x_0).$$
At fixed equal interval δ and τ=mδ tending to infinity the required release exponent per τ is −log(max(R(x,x),R(x0,x0)))/δ. Strict Cauchy for the mixed term. The dominant term exchanges at ρ*(δ)=log[(3−d)/(1+d)]/(3δ). It tends to 1/2 at high cadence. It describes the information available under a **specified** reference.

For fixed m, equally spaced δ=τ/m→∞, expand the positive sum
$$\sum_{j=0}^m {m\choose j} c^j[x^{m-j}(1-x)^j-x_0^{m-j}(1-x_0)^j]^2.$$
Leading S_m: m2^{m−1}exp[−(3+(3−6ρ)/m)τ] for ρ<1/2 (j=m−1); (3^m−2^m)exp(−3τ) at 1/2; exp[−6(1−ρ)τ] above. Two intervals, one of fixed length δ₁, attain rate min(3,6(1−ρ)) by a direct product expansion. For ρ<1/2 leading coefficient 2exp(3δ₁)(1+c₁)(x₁−x₀₁)², beating every fixed number of equal intervals. For any fixed m and any schedule that can adapt to the *sampled colors only*, each conditional self moment ≤C exp[−min(3,6(1−ρ))δ]. Backward induction bounds expected product by C^m times that exponential for duration τ. Use (a−b)²≤2a²+2b². Adaptive constant gains are not excluded by equal visible laws.

For a camera to match a continuous movie's sample cost to bounded factors, m of order at least τ² is necessary and sufficient. To match the rate alone, m/τ→∞ is necessary and sufficient. For either conditional multiplier, one-step loss in second moment is E Var(a_J | same/change). Relative to its continuous moment it is asymptotic at small δ to
$$c_r\delta^2,\quad c_r=[(1-r^2)^2+(r-r^2)^2]/4>0,\qquad r=2\rho-1\ \mathrm{or}\ -1.$$
Use J=2 vs 0 (same) and 2 vs 1 (changed), each with coefficient 1/4. The log loss is strictly positive at every δ and grows linearly at infinity for fixed ρ<1. Thus log loss ≥c δ²/(1+δ). Induct over arbitrary sampled-color designs, using convexity to obtain loss ≥c τ²/(m+τ). For equal small intervals, expansion gives the reverse order, mixed term negligible by the strict gap in the continuous exponents. At least this many intervals suffices since additional time points can be ignored. Cadence refers to instants within one release, not the number of independent restarts.

## Unknown hidden-swap rate

For full movie and a final sign Y from random readout, pure swaps at arbitrary hidden rate imply E[Z|J] constant for Z=(−1)^J Y. Given successful order and unbiased reveals this holds even at unequal rates w02,w03 or deterministic time-dependent rate functions. Sorting releases by J gives a permutation null test, as the binary sign distribution is determined by its mean. The alternative contrast between J=0,1 is 2ρ η exp[−(ν1−ρ)τ]. For fixed ρ>0 and alternatives with known visible exposure τ, project a_J onto the null span of (−1)^J. The closest null uses ν0=ν1+ρ. With common sign attenuation η>0 the squared residual is
$$\eta^2 e^{-2(\nu_1+\rho-2\rho^2)\tau}(1-e^{-4\rho^2\tau}).$$
This supplies a lower bound by comparing to that particular null and an upper via a projected linear statistic and its variance at fixed alternative. Estimated power depends on a lower bound on amplitude. An unknown arbitrarily small amplitude makes uniform power impossible. Distinguish a rate-optimal test designed for a fixed alternative from a generic test of independence. No claim of rate optimality of the 0-versus-1 stratification. No unqualified threshold at 1/2 in this composite problem. For the symmetric camera model with ν0 unknown, the finite-schedule projection is onto the null vector of observed interval sign products. Check feasibility of the projected scalar separately.

