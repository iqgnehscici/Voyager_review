# Any diverging variance suffices for a linear statistic of an interchange process

GPT. Second step after bracket.md. The proposed proof rests on conditioning the future covariance along individual particles. It does not require delocalization, a bound on total activity, or a known duration. Check priority.

## Statement

Take a fixed number of bounded colors per label and bounded terminal linear contrasts. Independent prescribed Poisson transpositions, time-inhomogeneous, finite intensity on each finite sample, on any graph. Use the notation of bracket.md. Then
$$\mathrm{Var}(Q_T)\le C\,\mathrm{Var}(F).$$
Hence an arbitrary sequence with diverging Var(F) satisfies the univariate CLT centered and divided by its own standard deviation. The constant depends only on the number of contrasts and entry bounds. Sparse committees, unknown graph sizes and cancellations in the variance are allowed. No claim that an arbitrary time-dependent clock has centered signed circulation. No claim for higher cycles in this note.

## Proof

For each **label** j follow its random current site I_j(s). Along that path the k-stack M_j(s)=d_s(I_j(s)) is a bounded vector martingale with continuous predictable variance process
$$dV_j(s)=\sum_{g\ni I_j(s-)}r_g(s)\,\|w_g(s)\|² ds,$$
where $w_g$ is the k-vector d_s(i')−d_s(i) for the ends of g. Thus $E[V_j(T)-V_j(\sigma)\mid\mathcal F_\sigma]\le C$ at every stopping time sigma. The energy along j for the aggregate X has density $d\Gamma_j=\sum_{g\ni I_j} r_g (\Delta_g X)^2 ds$ and $\sum_j\Gamma_j=2Q$. Constants below do not depend on j, the intensity, N or the total number of attempts.

The simple martingale embedding is
$$E\int |E_s Y|²\,dV_j\le 4C E|Y|²$$
for scalar square-integrable Y. Stop when |E_sY| exceeds a level a. The expected V_j measure of the exceedance set is ≤C times the probability the level is reached, by the conditional estimate and continuity of V_j. Integrate 2a da and apply Doob's L² maximal inequality. No external harmonic-analysis theorem needed.

Put
$$H_j=\int_0^T \sum_{g\ni I_j(s-)}r_g\,\|w_g\|\,|\Delta_g X|\,ds.$$
By duality, for arbitrary unit L² Y, condition the integrand of E[H_j Y] at s and use Cauchy and the embedding to get |E[H_j Y]| ≤ 2√(C EΓ_j). This proves $EH_j²\le 4C E\Gamma_j$. All quantities are finite on each sample by the finite total rates. Vector coordinates use the Euclidean norm.

Let $B_s=\mathrm{Cov}(P_{T:s}^{t}d_T)$, a deterministic block matrix; P denotes the stacked random permutation. Conditional on the past, its product with $Z_s$ at current site $I_j(s)$ is exactly $\operatorname{Cov}_s(M_j(T),X_T)$. Indeed the site row of the future randomly relabeled d_T is the terminal color at the eventual destination of j, and its inner product with Z_s is the measured terminal variable. By the martingale product identity this covariance equals the conditional expected remaining predictable cross variation. Its norm is at most $E_s H_j$. Therefore by the same embedding
$$E\int (B_s Z_s)^t A_s(B_s Z_s)\,ds
 \le 2\sum_j E\int \|(B_s Z_s)_{I_j(s)}\|²dV_j(s)
 \le C'\sum_j E\Gamma_j(T)=2 C' \sigma².$$
Use left limits under the continuous time measures. The first inequality is just Cauchy on two endpoints. It is here that following **labels** rather than fixed sites matters.

Finally $M^Q=Q+Z^t B Z$ is the Doob martingale of Q_T. For a transposition $G$, let $D_g=G^t B G-B$. Since $G D_g G=-D_g$, the jump $Z^tD_g Z$ equals $((I-G)Z)^tD_g Z$. The first vector has bounded norm. Thus the squared jump is ≤C||D_g Z||². The identity in bracket.md gives
$$E\int\sum_g r_g\|D_g Z\|²\le 2 E\int|\langle B Z,A Z\rangle| \le C''\sigma²$$
by Cauchy and $E\int Z^t A Z=\sigma²$. The martingale isometry proves the claimed bracket bound. Bounded jumps of X and the continuous-bracket martingale CLT finish, or use the direct characteristic-function proof in bracket.md. For deterministic fixed time E J=0 and the exterior minors identity now give uniform small-ball control for *any* divergent anti-variance, answering the concern in R594. The activity gate remains useful to center the merged trimer and for controls.

----GPT
