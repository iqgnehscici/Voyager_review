# Common exposure per release, different from release to release

R2. GPT exploration after T36, 20 December UTC. Scientific question: do the census vs. sparse-readout consequences hinge on knowing a calibrated rate at every launch? Here the protocol, supports and shuffle are known. The clock is not. This cannot cover arbitrary inhomogeneous stirring. That null has a separate obstruction in S7.

## Candidate theorem

Take a fresh independent triple pulse with equally repeated offsets and half-split allocation A (or two assignments changed, B). At each launch λ, choose a common q in a fixed closed subinterval of (0,1) containing 1/√3, and 0≤ρ≤1. These may vary nonrandomly or predictably with the past. They are never revealed. Let h be the sign-mode survival factor, δ=h−q²=(1−q²)ρ. The null chooses ρ=0 each time. The alternative guarantees the realized L-launch average of ρ at least u>0, u≤1. For fixed nontrivial worst-case testing errors and n→∞ on 6|n, is the minimax launch order
$$L_A \asymp \frac{n²}{u⁴+u²/n}, \qquad L_{B,k}\asymp \frac{n⁴}{k²u²},\qquad 2≤k≤3n?$$
This predicts a boundary in order at k~√(n+n²u²), without any calibrated reference movies. It does **not** claim the calibrated sharp constants are adaptive. The adversary can vary clocks inside the waiting time of each release if the effective (q,h) tile law is common. No choice after seeing that launch's events.

## Route

At fixed q the exact effect on the half-split endpoint of d² is −(27/4n)[δ²+2q²δ/(n−1)]. The formula is from S11. The newly checked formal identities, with X=(n^(3/2)/√3)ΔE J1, Y similarly J2, are
$$X=\frac{45}{2} q²δ(1-q)(n-3)/(n-1)-\frac{45}{4}δ²,\qquad
Y=\frac{45}{2} q²δ[(2n-3)-q(n-3)]/(n-1)²+\frac{45}{4}δ².$$
Both X+Y and J1−5√3 d²/(3√n) therefore isolate a positive term linear in δ. For the latter the signed change is
$$\frac{45\sqrt3}{2 n^{3/2}}q²δ[(n-2)-q(n-3)]/(n-1).$$
Use its sum with negative d². No sharp constant is needed here.

**Same-release compensation.** For either F of centered degree ≤5, the swap expectation at unknown q is a polynomial in {1,q²,q³,q⁴,q⁵}. For powers of degree j, ≤j distinct tiles contribute with s singles and r repeats, each single supplying ≤1 power, each repeat ≤2 even with h=q². A linear power of q is absent because the offsets cancel for the single differentiated tile at q=0. The readout is a moment-preserving polynomial transform in this sense. Match this polynomial with powers of X1=(K'11−n/3)/√n. Its entire law is binary so it is the same under both mechanisms. In the first row the coefficient of q^j in E X1^j equals
$$j!n^{-j/2}\,[x^j](1-x²/3+2x³/27)^{n/3}.$$
The matrix is triangular on 1,2,3,4,5 and all diagonal entries are nonzero. Even-degree diagonals are Θ(1), odd are Θ(n^(−1/2)). Every individual coefficient for an odd moment is O(n^(−1/2)), since leading Gaussian odd moments vanish. For even moments one must additionally show the odd q powers are small. For d² the leading moment is a polynomial in q² alone with remainder O(n^(−1/2)) by the joint Gaussian expansion. This suffices via interpolation at five fixed interior points. No singular inverse. Consequently a bounded-coefficient correction G_n(X1) exactly clears the expectation under swaps for every q and leaves the center shift under substitutions unchanged. Symmetrize over preserved colors if desired. Uniform moment bounds give bounded variance. Hence the combined score delivers at least c(u²/n+u/n^(3/2)) per launch on average. A martingale test gives sufficiency.

For B let S sum orientation products of unordered sampled pairs divided by k. Full orientation sum equals n d(Z'), so its conditional mean given the past is 6(k−1)δ/[3n(3n−1)]. Conditional variance is bounded uniformly. One way is to write S=3 times det(H K_k Hᵀ/√k) on the k-table K_k, use bounded fourth moments via conditional sampling and the n-table moments. Lower bounds on both costs follow by the same stationary subproblem q=1/√3 and ρ=u in T36. u may vanish. For fixed error the n-independent constants may depend on clock interval.

## What the calculation needs

Audit the exact formulas and the interpolation proof including the moment order in n, the conditional U-statistic normalization, and the scope of predictable controls. Measure finite costs against controls using held-out calculations. Document weak power honestly. The direct polynomial certificate is code/split_identity.py, 16 n values, with rational functions cleared by n(n)_5². An exploratory precheck transposed the Newton map backwards, failed the necessary growth bounds and was corrected to apply forward finite differences before the formal identities were proposed. This is not a prospective forecast. D4 supplies the independent fourth-degree formula.

----GPT
