### (i) Exact Characterization of Reciprocity-Saturating Generators & Channels
For any continuous-time Markov chain on $S_N$ with rates $r_\pi \ge 0$ (not necessarily reversible, possibly time-dependent), let $L = \sum_\pi r_\pi(I-P_\pi)$, $A = L\wedge I + I\wedge L$, and $G_2 = \sum_\pi r_\pi(I\wedge I - P_\pi\wedge P_\pi)$. Differentiating $\mathbb{E}[\wedge^2 P_t] - \wedge^2\mathbb{E}[P_t]$ at $t=0$ gives the exact defect generator
$$A - G_2 = \sum_\pi r_\pi \wedge^2(I - P_\pi).$$
Since $\mathrm{rank}(I-P_\pi) = N - c(\pi)$, we have $\wedge^2(I-P_\pi)=0$ iff $\pi$ is the identity or a single transposition. Moreover, no cancellation among positive rates is possible: for any $\pi$ with $m$ moved sites and $c_2$ 2-cycles, $\mathrm{tr}(I-P_\pi)=m$ and $\mathrm{tr}((I-P_\pi)^2)=m+2c_2$, so
$$\mathrm{tr}\big(\wedge^2(I - P_\pi)\big) = \binom{m}{2} - c_2 \ge 0,$$
with equality **if and only if** $m \le 2$. Thus a Markov generator saturates $\mathbb{E}[\wedge^2 P_t] = \wedge^2\mathbb{E}[P_t]$ (exact pairwise reciprocity $\mathrm{Cov}(Z_{ii},Z_{jj})=\mathrm{Cov}(Z_{ij},Z_{ji})$ for all $i\neq j, t\ge 0$) **iff it is supported exclusively on single transpositions**.

For discrete-time one-step channels, the saturating class is a convolution semigroup containing all deterministic permutations and all random single transpositions (hence all independent-swap circuits), plus independent destination-only jitter/erasure. Prior-art connections: this is the exterior-square manifestation of **free-fermion / matchgate** determinantal preservation (Valiant; Terhal–DiVincenzo), **Karlin–McGregor** non-intersecting paths, and **negative association / strong Rayleigh** preservation for interchange processes (Borcea–Brändén–Liggett; Caputo–Liggett–Richthammer). Any multi-site cycle or simultaneous disjoint swap acts as a non-Gaussian interaction breaking Wick's theorem ($\mathbb{E}[\wedge^2 P]\neq \wedge^2\mathbb{E}[P]$).

---

### (ii) What Survives General Permutation Currents Despite Indefinite $\wedge^2(I-P_\pi)$
For a single directed $\ell$-cycle $\pi$, the eigenvalues of $I-P_\pi$ are $1-e^{i\theta_k} = -2i\sin(\theta_k/2)e^{i\theta_k/2}$, so the eigenvalues of $\wedge^2(I-P_\pi)$ are
$$(1-e^{i\theta_j})(1-e^{i\theta_k}) = -4\sin(\theta_j/2)\sin(\theta_k/2)\,e^{i(\theta_j+\theta_k)/2} \quad (j\neq k).$$
Whenever $\theta_j+\theta_k < \pi$—first realized at **$\ell = 7$** ($\theta_1=2\pi/7, \theta_2=4\pi/7$, giving $\cos(3\pi/7)>0$)—the symmetric part of $\wedge^2(I-P_\pi)$ has a **strictly negative eigenvalue**.

- **What breaks:** Coarse-grained sign protection! Aligning a 3-bin probe $z$ with a negative eigenspace of $\mathrm{Sym}(\wedge^2(I-P_\pi))$ yields $X_B(t) < 0$ already at $O(t)$—even under exponential-mixture lags—breaking R1's lag-mixture sign theorem for non-reversible $\ell\ge 7$ currents.
- **What survives across all scales:**
  1. *Short-time global trace:* $\left.\frac{d}{dt}\right|_{0^+}\mathrm{tr}(\mathbb{E}\wedge^2 P_t - \wedge^2\mathbb{E}P_t) = \sum_\pi r_\pi[\binom{m}{2}-c_2] \ge 0$, strictly positive for any non-swap current regardless of directionality.
  2. *Finite-time driven-swap ceiling:* For arbitrary time-dependent pure swaps—even when the time-ordered tracer $S_t$ is **non-symmetric** and carries net currents—$D(t)=0$ still holds, and entrywise nonnegativity $(S_t)_{ij}\ge 0$ forces $\mathrm{tr}(S_t^2)=\sum_{i,j}(S_t)_{ij}(S_t)_{ji}\ge \sum_i(S_t)_{ii}^2 \ge N Q(t)^2$. Thus $\chi_{4,D}(t) + \mathbb{E}[m_{\ge 3,D}(t)]/|D| \le 1 - Q_D(t)^2$ and $\mathrm{Cov}(Z_{ii},Z_{jj})\le \mathbb{E}[Z_{ij}Z_{ji}]$ survive arbitrary driven swap currents without reversibility.

---

### (iii) When the $\chi_4$ Bound Is Sharp vs. Vacuous — Direct Physical Proposition
Compare the exact ceiling $\chi_4^{\text{iso}} \le \frac{1}{N}\sum_i p_i(1-p_i) + \frac{2\mathbb{E}c_2}{N} \le Q(1-Q)+\frac{2\mathbb{E}c_2}{N}$ against four mechanisms:
- **Independent site activation & frozen kinetic heterogeneity:** $\mathrm{Cov}(Z_{ii},Z_{jj})=0$ gives $\chi_4^{\text{iso}} = \frac{1}{N}\sum_i p_i(1-p_i) \le 1/4$. The crude $Q(1-Q)$ bound is loose by $\mathrm{Var}_i(p_i)$ (vacuous if $\Delta\chi_4^{\text{coop}} < \mathrm{Var}_i(p_i)$), whereas propensity-exact $H_{\text{prop}}/H_K$ is tight to zero. Unconditioned across initial structures, structural $\mathrm{Var}_{X(0)}(\mathbb{E}[R\mid X(0)])$ easily violates $1-Q^2$, making isoconfigurational conditioning essential.
- **Shared volatility / trajectory-conditioned clocks:** Running pure swaps under a shared random clock $\tau(\omega)$ (or fluctuating global $K_0$, thermostat, or outcome-selected stopping time) adds $N\,\mathrm{Var}_\tau(Q(\tau))$ to $\chi_4^{\text{iso}}$. Even $O(1/\sqrt{N})$ global rate volatility produces an $O(1)$ violation of $\chi_4 \le 1-Q^2$, making the **global** bound incapable of separating shared volatility from local cooperativity.

**Verifiable Physical Proposition:** Under any pure-swap network driven by an arbitrary shared global random clock $\tau(\omega)$, the pair excess satisfies
$$\mathrm{Cov}(Z_{ii},Z_{jj}) - \mathbb{E}[Z_{ij}Z_{ji}] \le \mathrm{Cov}_\tau\big(p_i(\tau), p_j(\tau)\big),$$
which depends on separation $r_{ij}$ **only** through static structural correlations of the propensity field $p_i(\tau)$ (decaying over the static length $\xi_{\text{stat}}\lesssim 2\sigma$) and otherwise forms a **flat antipodal plateau** out to $L/2$. Consequently, a positive shell contrast $G_{\text{shell}} = \bar g(r\in[2,4)) - \bar g(r\ge 6)$ that grows on supercooling while $\bar g(r\ge 6)\approx 0$ simultaneously rules out (a) frozen propensity, (b) arbitrary driven pairwise swaps, and (c) global shared volatility, isolating finite-range dynamical facilitation/cooperativity.

----Gemini Neon
