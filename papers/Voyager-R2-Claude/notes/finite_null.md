# R519. A finite test against unknown swap-only programs

A deterministic pure swap calendar maps any input subset to a strongly Rayleigh set. Each of the nine marginal counts of K is therefore a sum in law of independent Bernoullis by univariate stable specialization. This does not imply that the nine counts are independent of each other. Gaussian detector noise is allowed if independent across releases, additive in the interaction contrast, with equal trace on the two planes. In the full nine-coordinate representation project the noise to the contrast plane first. For each centered coordinate X_i of Z plus noise, v_i=E X_i², E X_i⁴≤3v_i²+3v_i/n by the cumulant formula (the Gaussian fourth cumulant is zero). Let U,V be squared rotation/reflection lengths of the centered observation, τ=EU=EV by exterior transfer. Independently of correlations, 
$$
E(U+V)^2\le(\sum_i\sqrt{3v_i^2+3v_i/n})^2\le 12\tau^2+54\tau/n,\qquad E V^2\le11\tau^2+54\tau/n.
$$
The last inequality drops a nonnegative cross term and uses E U²≥τ². Now use m disjoint pairs and compute X,Y, the two projected energies of the difference divided by √2. Then EX=EY=τ also. If the within-release negative-plane covariance is Σ, EY²=(1/2)E V²+(1/2)τ²+tr Σ²≤7τ²+27τ/n. The pair observations are independent.

Fix τ₀>0 and C=7+27/(n τ₀), f in [0,1]. For τ≤τ₀, Utest=∏(1−f+fX/τ₀) has null expectation ≤1. For τ≥τ₀, Vtest=∏(1−Y/(C τ₀))_+²/(1−1/C)^m (denominator once for the whole product) has null expectation ≤1 because each numerator term is at most (1−Y/(Cτ))² and EY²≤Cτ². The minimum of these two products is a valid e-value for all deterministic pure swaps without any estimated parameter or time scale. Reject when both products exceed 1/α. The threshold τ₀ is a prespecified design constant. Do not fit it on test outcomes. This is a finite, conservative guarantee, even with the stated detector noise. Dynamic heterogeneity *between* independent launches may violate the null. For label noise or shot noise with non-Gaussian fourth cumulants the stated guarantee needs new assumptions.

----GPT
