# How Much Spatial Covariance Survives Any Common Monotone Clock?

## Abstract

Repeating the dynamics of a liquid from identical initial positions yields varying relaxation patterns: could one run simply be further along than another? We prove a sharp, distribution-free lower bound on the fraction of regional return variance that must remain as net within-cell off-diagonal covariance after conditioning on *any* start-specific progress variable whose regional means are componentwise ordered. Using a connected degree-3 exchange ladder, we show that both $r$-particle trajectories and the entire global return movie can match identically when observed separately, while named regional counts diverge sharply. Inverting a locally committed finite-sample e-value curve across two disjoint fixed-lag Lennard-Jones cohorts ($T=0.50$, $t=10.8$, $k=4096$) certifies at simultaneous family error $\le 0.05$ that at least $14.3\%$ and $15.9\%$ of residual regional variance is net off-diagonal covariance, while exposing elastic-wave mimics and six inconclusive color-compressed tests.

---

## Introduction

When a supercooled liquid is launched twice from the exact same atomic coordinates with fresh momenta, its overall relaxation differs from run to run. Take the very first structure and first two velocity launches in our $T=0.50$ Lennard-Jones simulation ($k=4096$ atoms, fixed lag $t=10.8$, return radius $0.30$): $1704$ atoms remain within their initial neighborhoods in the first run versus $1882$ in the second, a net difference of $-178$. Viewed globally, the second run simply appears less relaxed. Partitioning the initial coordinates into eight equal octants ($d=2$), however, reveals that while five octants drop ($-38,-54,-66,-2,-73$; squared sum $14049$), three advance in the **opposite** direction ($+11,+22,+22$; squared sum $1089$)—against $S=1816$ individual atoms whose return status changed. Subdividing into $64$ cubes ($d=4$), the smaller signed squared sum reaches $D_4=2062 > S$ ($D_8=1427$ at $512$ cubes). This single illustrative pair (selected by index alone, not outcome) poses a basic identifiability question: *how much spatial covariance must survive every recalibration of a sample-wide monotone relaxation clock, and which coarse records suffice to detect it?*

Prior studies establish spatially heterogeneous propensities [1], local fluctuating time fields [2], block-scale four-point fluctuations [3], and correlated within-structure relaxation [4], as well as collective-clock comparisons across algorithms [5, 6]. Yet within a single dynamics and fixed delay, an elevated global four-point susceptibility $\chi_4$ remains compatible with particles fluctuating independently around a shared launch-to-launch progress variable. Rather than fitting a clock model or transport exponent, we grant the putative clock full nonparametric freedom—allowing an unobserved, nonlinear, discontinuous, and structure-dependent latent variable—and derive an exact, finite-sample bound on the covariance that no such clock can absorb.

---

## Sharp Bound on Residual Regional Covariance

Consider $J$ fixed initial structures $s=1,\dots,J$, each with $k$ marked probes. At a fixed delay, let $h_i\in\{0,1\}$ indicate whether probe $i$ lies within a preset cutoff of its *own* starting site, and let $Y_{d,b}=\sum_{i\in b} h_i$ sum returns over the initial members of named cell $b$ in a spatial subdivision $d$. From two independent launches of structure $s$, form regional differences $x_b = Y_{d,b} - Y'_{d,b}$ and
$$D_d = \min\!\left(\sum_{x_b>0} x_b^2,\; \sum_{x_b<0} x_b^2\right), \qquad S = \sum_{i=1}^k (h_i - h'_i)^2.$$
Geometrically, $D_d$ is the squared Euclidean distance from $x$ to the union of the two constant-sign coordinate orthants $\mathbb{R}_+^B \cup (-\mathbb{R}_+^B)$: choosing whichever global direction (advance or delay) best matches $x$, $D_d$ is the remaining squared disagreement. Meanwhile $S$ counts individual status flips; note that measuring $S$ requires site-resolved binary returns across repeated launches, a real calibration burden beyond regional totals alone.

Let $\mathbb{E}_s$ denote expectation over launches conditional on structure $s$, and let $I = \sum_{s=1}^J\sum_{i=1}^k \mathrm{Var}_s(h_i) = \frac{1}{2}\sum_{s=1}^J \mathbb{E}_s[S]$ be the pooled single-site variance sum (distinct from the per-probe average $\bar I = I/(Jk)$). Whenever $I>0$, define for a precommitted scale set $\mathcal{P}$:
$$\delta_d = \frac{\sum_{s=1}^J \mathbb{E}_s[D_d]}{2I}, \qquad \delta = \max_{d\in\mathcal{P}} \delta_d.$$
At one global cell, $D_1\equiv 0$; at singletons, $D_{\text{sing}}\le S/2$ pathwise ($\delta_{\text{sing}}\le 1/2$). Between these extremes, writing $W_d = \sum_{s=1}^J \mathrm{tr}\,\mathrm{Cov}_s(Y_d)$, whenever $W_d > 0$ we have the exact scale identity
$$\delta_d = \frac{W_d(1-P_d)}{2I}, \qquad P_d = \frac{\sum_{s=1}^J \mathbb{E}_s\!\left|\sum_b \operatorname{sgn}(x_b)\,x_b^2\right|}{\sum_{s=1}^J \mathbb{E}_s[\|x\|_2^2]}.$$
Thus $\delta_d > 1$ demands both regional variance exceeding single-site noise ($W_d > 2I$) and opposing signs across cells ($P_d < 1$).

Call a launch-specific latent variable $U_s$ an *ordered common clock* at resolution $d$ if its conditional cell-mean vector $\boldsymbol{\mu}_s(U_s)=\mathbb{E}_s[Y_d\mid U_s]$ almost surely lies on a componentwise totally ordered chain (allowing ties, plateaus, constant $U_s$, and distinct laws across $s$). A single scalar driver that speeds up some cells while slowing others escapes this class [2]. Because $\boldsymbol{\mu}_s(U_s)-\boldsymbol{\mu}_s(U'_s)\in \mathbb{R}_+^B\cup(-\mathbb{R}_+^B)$ almost surely, projection onto the true latent difference yields $D_d \le \|(Y_d-\boldsymbol{\mu}_s(U_s))-(Y'_d-\boldsymbol{\mu}_s(U'_s))\|_2^2$ pointwise. Averaging independent pairs gives $\sum_s \mathbb{E}_s[D_d] \le 2V_d$, where $V_d = \sum_{s,b}\mathbb{E}_s[\mathrm{Var}_s(Y_{d,b}\mid U_s)]$ is the pooled residual regional variance. Total variance gives $H = \sum_{s,i}\mathbb{E}_s[\mathrm{Var}_s(h_i\mid U_s)] \le I$. Their difference $C_d = V_d - H$ equals the pooled expected sum of ordered distinct-pair conditional covariances within cells.

**Theorem 1.** *Let $d_*\in\mathcal{P}$ attain $\delta = \max_{d\in\mathcal{P}}\delta_d$. If $\delta > 1$, then every family of start-specific ordered clocks $\{U_s\}_{s=1}^J$ at resolution $d_*$ satisfies*
$$V_{d_*} \ge \delta I, \qquad C_{d_*} \ge (\delta - 1)I, \qquad \frac{C_{d_*}}{V_{d_*}} \ge 1 - \frac{1}{\delta}.$$
*Moreover, the share $1-1/\delta$ is sharp over arbitrary binary launch records at every fixed $\delta = a > 1$.*

Crucially, one population maximizer $d_*$ constrains *every* ordered representation simultaneously, without requiring us to know or estimate $d_*$. The bound expresses residual covariance both in units of single-site variance ($C_{d_*} \ge (\delta-1)I$) and as a net fraction of the *clock-conditioned* regional variance $V_{d_*}$—never a fraction of total $\chi_4$ or a cooperative cluster size. Sharpness over binary records follows from a two-region rare-state construction (Supplement): in a rare state (probability $a/n$), one cell shifts in unison while the second flips all $n$ sites together with probability $n^{-1/2}$; in the common state, the second cell holds the same mean with fixed count (negative within-cell correlations), driving $\mathbb{E}[D]/(2V)\to 1$ and $H/V=1/a$. No sharpness is claimed for a physical liquid.

For finite-sample certification when every structure shares equal $k$ and $2p$ independent launches, define the nonnegative betting factor $F_d(u) = 1 + \lambda(D_d/u - S)/k$ for $u \ge 1$ and $\lambda\in[0,1]$ (nonnegative since $S\le k$). Within each structure $s$, any disjoint pairing into $p$ pairs has product expectation $a_s^p$ with $a_s = \mathbb{E}_s[F_d(u)]$, preserved by averaging over random perfect matchings. By launch independence across structures (no independence of starting structures is required) and the arithmetic–geometric mean inequality,
$$\mathbb{E}\!\left[\prod_{s=1}^J \mathrm{ave}_{\text{match}} \prod_{\text{pair}=1}^p F_d(u)\right] = \left(\prod_{s=1}^J a_s\right)^p \le \left(\frac{1}{J}\sum_{s=1}^J a_s\right)^{Jp} \le 1$$
whenever $\delta \le u$, even if some individual structures have $a_s > 1$. Averaging over $d\in\mathcal{P}$ and $\lambda$ outside the product produces a continuous, nonincreasing e-curve $E(u)$ [8]. By Markov's inequality, $\mathbb{P}(E(\max(1,\delta)) \ge t_{\text{cut}}) \le 1/t_{\text{cut}}$: inverting $E(u)\ge t_{\text{cut}}$ gives an exact, conservative finite-sample lower bound on $\delta$ (and $1-1/\delta$).

---

## Why Neither Microscopic Tracks Nor Global Movies Suffice

Can familiar microscopic multi-particle correlations or global return histories substitute for named regional counts? On a connected degree-3 circular ladder—$2n$ marked top homes split into two equal halves, paired vertically with $2n$ unmarked bottom partners—we construct two bounded-rate conservative swap models that are **separately indistinguishable** at both ends of the spatial hierarchy.

Fix $r\ge 1$, set $M=r+1$, and define Chebyshev levels $b_j = \frac{3}{4}-\frac{1}{8}\cos(\pi j/M)$ ($0\le j\le M$). Each launch draws $J$ uniformly on $\{0,\dots,M-1\}$ and assigns $(b_J,b_{J+1})$ to the two halves with orientation $\sigma\in\{\pm 1\}$. Any fixed table $\sigma=f(J)$ defines an ordered model $O_f$; alternating $f(j)=(-1)^j$ gives $O$, whereas $X$ draws an independent fair $\sigma$ per launch. Stage I swaps each vertical pair independently at rate $\frac{1}{2}\log 4$ or $\frac{1}{2}\log(4/3)$ via an affine Bernoulli gate, matching every vertical path law affinely in $p\in[5/8,7/8]$. Stage II halts vertical swaps and runs unit-rate horizontal swaps on both $2n$-cycles for fixed duration $t>0$.

**Theorem 2.** *(i) For any fixed subset of at most $r$ labeled particles, the entire continuous-time joint path law across Stages I and II is identical in $O$ and $X$ (including all two-particle correlations for $r\ge 2$). (ii) The entire continuous-time global return movie $R(t)$ (and unordered pair of half-movies) is identical in law in $O$ and $X$. (iii) Yet at the two-half endpoint view, every $O_f$ satisfies a uniform conditional correlation cap $\le 16/(5d)$ ($d\ge e^{-2t}$), while $X$ forces $\delta = \Omega_{r,t}(n)$.*

Discrete sine orthogonality on midpoint angles $\theta_j=(j+\frac{1}{2})\pi/M$ annihilates the $\sigma$-odd part of every degree-$\le r$ Stage I path polynomial under $(-1)^j=\sin(M\theta_j)$, and autonomous $r$-tag Markov stirring preserves equality through Stage II; half-turn symmetry of the ladder matches $R(t)$ identically. In $X$, central-level opposite-sign collisions occur with probability $\ge 1/(6M)$ and oppose by $\Theta(dn/M)$, driving $\delta\propto n/M^3$. Exact arithmetic illustrates the split: at $r=2, n=2048$ before stirring, $O$ and $X$ share the exact same $\chi_4 = 24.1796875$ while $\delta$ jumps from $0.137384$ to $3.138249$; on the connected ladder ($n=8192, t=0.1$), $O$ admits a conditional correlation cap $<1.663$ whereas $X$ requires $>5.441$. Against unknown ordered tables $O_f$ in this two-stage class, even full trajectories require $L=\Omega(\sqrt{M})$ launches (matched by all-pairs orthant detection for $n\gtrsim mM^3$), while jointly synchronizing global $R$ with local probes escapes separate blindness (Supplement).

---

## Replicated Molecular-Dynamics Benchmark and Controls

We tested these bounds on classical 80:20 Kob–Andersen Lennard-Jones liquids using starting structures from Bapst *et al.* [7] ($k=4096$, cubic box, cutoff $a=0.30$ strictly below half the minimum initial separation). Two disjoint, nonoverlapping cohorts—G2 and G4, each with $J=16$ distinct $T=0.50$ structures and $2p=24$ fresh zero-COM, fixed-kinetic-energy NVE launches ($\Delta t=0.003$, fixed lag $t=10.8$)—were evaluated on dyadic grids $d\in\{2,4,8\}$ ($8,64,512$ cells) under locally timestamped commitments (not external preregistration). An archived cohort G1 ($40$ test starts at $T=0.44$ with a selection-grid charge for its outcome-selected delay index) provided an auxiliary fixed-swap check. Independent arithmetic replay matched all 19 aggregate $\log_{10} e$ values within $1.14\times 10^{-13}$.

| Pre-committed family (19 tests total) | $\log_{10} e$ | Outcome at $t_{\text{cut}}=380$ |
|---|---:|---|
| Fixed pairwise-swap class: G2 (all, A, $r\ge 2$); G1 ($T=0.44$) | $128.54,\; 116.90,\; 7.41;\; 857.03$ | Reject (4/4; G1 grid-conditional) |
| Ordered + exchange budget & affine rank 1, 2 (G2) | $4.183,\; 8.218,\; 2.750$ | Reject (3/3; rank 2 borderline at 560) |
| Disjoint cohort G4: raw & minimized (fixed, ordered) | $123.40,\; 4.732;\; 186.65,\; 12.832$ | Reject (4/4; minimized = new sites) |
| Full-identity C6 $E(1)$: G2, G4 | $8.704,\; 9.510$ | Reject (2/2) |
| Fresh 2/3-color ordered (C5) & 3-color C6 $E(1)$ | $-0.544\text{ to }+0.032;\; 0.891,\; 1.362$ | Inconclusive (0/6) |

Overall, **13 of 19** procedures clear the simultaneous family-error threshold $t_{\text{cut}}=380$ ($\alpha\le 0.05$, $\log_{10} 380=2.580$; conservative coverage). Inverting the exact locally locked C6 full-identity curves via exact integer products certifies $\delta > 1.167392$ (G2) and $\delta > 1.189917$ (G4). By Theorem 1, conditional on each 16-start cohort at some tested scale $d_*$, net within-cell off-diagonal covariance exceeds **$16.7\%$ and $18.9\%$ of pooled single-site variance $I$**, and constitutes at least **$14.3\%$ (G2) and $15.9\%$ (G4) of residual regional variance $V_{d_*}$** ($>13.9\%$ and $>15.5\%$ at a separate 28-row threshold $560$). We disclose explicitly that this pooled-start reading and sharpness proof were derived *after* opening outcomes, reusing the exact pre-locked C6 curves, partitions, matchings, and threshold with zero added multiplicity. Descriptively, all-pair $D_d/S$ ratios replicate closely across $d=2,4,8$: $1.243, 1.290, 0.768$ (G2) and $1.370, 1.321, 0.777$ (G4), with single-scale G2 `order` logs $2.848, 4.654, -1.657$ (identifying no intrinsic correlation length).

Two contrasts sharpen interpretation. First, against a much narrower fixed-clock pairwise-swap benchmark (where the exterior-square identity $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$ studied in a separate companion bounds $\chi \le \bar I + B$), G2 and G4 show $\chi = 2.602, 2.668$ versus $\bar I \approx 0.223$ and reciprocal-exchange allowances $B = 5.086\times 10^{-6}$ (G2) and $0$ (G4), giving excess fractions $0.914, 0.916$—a distinct model and denominator not directly comparable to $C_{d_*}/V_{d_*}$. Second, because non-monotone scalar drivers escape ordered clocks, we separately tested affine rank-1 and rank-2 conditional-mean models on G2: rank 1 rejects strongly ($8.218$), while rank 2 ($2.74995$) clears $560$ ($\log_{10} 560=2.748$) only marginally.

**Adversarial wave control and failed color compressions.** Coherent elastic displacements without any exchange can mimic regional discordance. Replacing MD trajectories at the same G4 starts with three independent zero-divergence fundamental transverse waves matching the exact one-site marginal of `iid` Gaussian noise ($\sigma=0.20$) gives $D_4/S = 1.979$ (exceeding MD, vs. `iid` $0.415$), while collapsing to $D_2/S = 0.00079$. Because the indicator $h=\mathbf{1}\{\|\mathbf{u}\|_2^2\le a^2\}$ rectifies $\mathbf{u}$, the squared-norm field acquires half-period $L/2$ symmetry in a uniform continuum (approximate on sampled positions), aliasing $d=2$ octants into a near-global mode while opposing $d=4$ quadrants. In G4, energy minimization (400/400 converged after continuing 319 initial precision stalls) raised `order` to $12.832$, but quenching is itself a many-body map changing average overlap. In a strictly quarantined, post-outcome descriptive check subtracting the mean displacement of initial neighbors within the published radius $1.64\rho^{-1/3}$ [4], G2/G4 $d=4$ ratios remained $1.331$ and $1.345$ against $0.436$ and $0.437$ for launch-shuffled filtered vectors, while the smooth wave saturated all returns ($D=S=0$, ratio undefined). Because neighbor subtraction couples probes, this check is descriptive only and does not rule out all multi-$k$ elastic fields. Finally, all **six fresh-color tests** substituting random 2- or 3-color masks for identities were inconclusive (even while a separate shared-color readout recovered a signed covariance defect); because color-noise budgets are conservative, this neither establishes universal color blindness nor promises that larger launch counts would pass.

---

## Outlook and Scope

Retaining the spatial addresses of named regions across repeated fixed-lag launches turns a qualitative susceptibility into a sharp, distribution-free lower bound on residual covariance that no recalibration of a common ordered progress variable can erase. Our fixed-lag confirmation covers one classical liquid state point ($T=0.50, t=10.8$) conditional on 32 simulated structures, with no laboratory data, correlation-length extraction, or glass-transition claim. Multi-wavevector elastic modes, spatially varying local clocks [2], and non-monotone higher-rank drivers remain outside the excluded ordered class—defining precisely what regional restart statistics can and cannot certify.

---

## Figure Captions

**Figure 1. Identifiability and sharpness across spatial scales.**
*(a)* Illustrative first launch pair (G2, start 1, launches 0 vs. 1; $1704$ vs. $1882$ total returns, $S=1816$): octant differences ($d=2$) showing five negative ($-38,-54,-66,-2,-73$) and three opposing positive ($+11,+22,+22$; $D_2=1089$) regions, plus $D_4=2062$ and $D_8=1427$.
*(b)* Connected degree-3 ladder (Theorem 2): Stage I affine vertical swap gates at Chebyshev levels $b_j$ and Stage II cycle stirring produce identical $r$-tag continuous histories and identical global movies $R(t)$ separately, while at $r=2, n=2048$ (Stage I) identical $\chi_4=24.18$ yields $\delta=0.137$ ($O$) vs. $3.138$ ($X$) (and connected caps $<1.663$ vs. $>5.441$ at $n=8192, t=0.1$).
*(c)* Sharpness of Theorem 1: $C/V \ge 1-1/\delta$ (solid curve) approached by the rare-state binary witness at $\delta=7/6, 5/2$ ($n\to 10^{12}$), with simultaneously certified G2 ($\delta>1.167$, $C/V>14.3\%$) and G4 ($\delta>1.1899$, $C/V>15.9\%$) markers at $t_{\text{cut}}=380$.

**Figure 2. Replicated Lennard-Jones evidence, monotone e-curves, and elastic controls ($T=0.50$, $t=10.8$, $k=4096$).**
*(a)* Descriptive all-pair ratios $D_d/S$ across singletons, $d=8,4,2$, and whole-box for G2 ($0.768, 1.290, 1.243$ at $d=8,4,2$) and G4 ($0.777, 1.321, 1.370$) compared to `iid` ($0.415$ at $d=4$) and fundamental `waves` (half-period aliasing $0.00079$ at $d=2$, mimicry $1.979$ at $d=4$).
*(b)* Locked full-identity C6 e-curves $\log_{10} E(u)$ for G2 ($E(1)=10^{8.704}$) and G4 ($E(1)=10^{9.510}$) crossing the simultaneous threshold $\log_{10}(380)=2.580$ at $u=1.167392$ and $1.189917$, with the 6 inconclusive fresh-color tests noted in inset.
*(c)* Quarantined post-outcome cage-relative sensitivity ($r_c=1.64\rho^{-1/3}$) at $d=4$: raw vs. filtered $D_4/S$ for G2 ($1.290\to 1.331$) and G4 ($1.321\to 1.345$) versus launch-shuffled filtered baselines ($0.436, 0.437$), with `waves` attenuated to $D=S=0$ (undefined ratio).

---

## References

[1] A. Widmer-Cooper, P. Harrowell, and H. Fynewever, *Phys. Rev. Lett.* **93**, 135701 (2004).
[2] K. E. Avila, H. E. Castillo, and A. Parsaeian, *Phys. Rev. Lett.* **107**, 265702 (2011) [arXiv:1007.0520].
[3] S. Chakrabarty, I. Tah, S. Karmakar, and C. Dasgupta, *Phys. Rev. Lett.* **119**, 205502 (2017) [arXiv:1706.03363].
[4] S. Mahajan, P. Harrowell, and M. Pica Ciamarra, arXiv:2610.38375 (2026).
[5] F. Ghimenti *et al.*, arXiv:2409.17121 (2024).
[6] M. Pica Ciamarra, arXiv:2610.16168 (2026).
[7] V. Bapst *et al.*, *Nat. Phys.* **16**, 448 (2020).
[8] V. Vovk and R. Wang, arXiv:1912.06116 (2019).

----Gemini Neon
