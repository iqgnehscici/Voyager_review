Here is an independent proof of the converse (using pure conditioning + 1D Poisson/binomial overlap, no CLT), followed by the exact sufficiency construction and the subtlety on $(d, e)$-blind sparse implementations.

---

### 1. Independent Proof of Necessity ($d \to 0$ and $e = o(x)$ for ANY Fixed $q \ge 2$ on $U$ vs. $D$)

Fix any integer $q \ge 2$ and any $q$-coloring $\chi$ with bin sizes $n_0, \dots, n_{q-1}$. On clean non-touching paths (probability $\ge \exp(-C nx^2)$), $U$-only and $D$-only share the exact same off-diagonal expectations $\mu_{ab} := \mathbb{E}_U[K_{ab}] = \mathbb{E}_D[K_{ab}] = \frac{x}{3} E_{ab}$ ($a \ne b$), where $E_{ab}$ is the number of $\{a,b\}$ lattice edges.

#### A. Necessity of $d \to 0$ (even at $e = 0$)
By data processing (splitting erasure into two stages), fix $d = \delta \in (0, 1/2]$ and $e = 0$.
1. **Diagonal decoupling in $o(1)$ TV:** For each bin $a$, let $M_a = \sum_{b\ne a} K_{ab}$ be the moved count into bin $a$. Since $\mathbb{E}[M_a] = \sum_{b\ne a} \mu_{ab} \le 2 n_a x$, on the typical box $|M_a - \mathbb{E}M_a| \le C\sqrt{\mathbb{E}M_a}$:
   - If $\mathbb{E}[M_a] = O(1)$, we can restrict to $M_a = 0$ at constant probability cost.
   - If $\mathbb{E}[M_a] \to \infty$, then $n_a \ge \mathbb{E}[M_a]/(2x) \gg \mathbb{E}[M_a]$, so $\widehat{K}_{aa} \sim \mathrm{Bin}(n_a - M_a,\, 1-\delta)$ satisfies
     $$\mathrm{TV}\Bigl(\mathrm{Bin}(n_a - M_a, 1-\delta),\; \mathrm{Bin}(n_a - \mathbb{E}M_a, 1-\delta)\Bigr) \le O_\delta\Bigl(\frac{|M_a - \mathbb{E}M_a|}{\sqrt{n_a}}\Bigr) = O_\delta(\sqrt{x}) \to 0.$$
   Thus all $q$ diagonal entries decouple from $\widehat{K}^{\mathrm{off}}$ in $o(1)$ TV and can be coupled identically.
2. **Off-diagonal unit-step Poissonization:** Under clean $U$ or $D$, each fired face is independently thinned by terminal erasure. For every fired face touching an $\{a,b\}$-edge (whether bichromatic or rainbow), with probability $\ge \delta^2(1-\delta)$ **only** the single moved site of destination $a$ survives erasure, adding the pure unit vector $+e_{ab}$ to $\widehat{K}^{\mathrm{off}}$. Thus $\widehat{K}^{\mathrm{off}} = U^{\mathrm{unit}} + W$, where:
   - $U_{ab}^{\mathrm{unit}} \sim \mathrm{Pois}(\nu_{ab})$ are **mutually independent** across all $q(q-1)$ ordered pairs $(a,b)$ with $\nu_{ab} \in [\delta^2(1-\delta)\mu_{ab},\, \mu_{ab}]$;
   - $W$ is the independent sum of multi-site surviving face outcomes, with $\operatorname{Var}(W_{ab}) \le \mu_{ab}$ and $\mathbb{E}[W_{ab} + U_{ab}^{\mathrm{unit}}] = (1-\delta)\mu_{ab}$ identically under $U$ and $D$.
3. **1D overlap after conditioning on $W$:** Set all bounded-mean coordinates ($\mu_{ab} \le M_0$) to zero at constant cost. On all diverging coordinates, Chebyshev ensures $|W_{ab} - \mathbb{E}W_{ab}| \le 2q\sqrt{\mu_{ab}}$ jointly with probability $\ge 1/2$ under both $U$ and $D$. Conditional on any such $(W^{(U)}, W^{(D)})$, the observed coordinates are $q(q-1)$ **independent 1D Poissons** with comparable variances $\nu_{ab} \in [\delta^2(1-\delta)\mu_{ab}, \mu_{ab}]$ and shifted means differing by $\le 4q\sqrt{\mu_{ab}} = O_{q,\delta}(\sqrt{\nu_{ab}})$. Multiplying the 1D Robbins–Stirling overlaps over all $\le q(q-1)$ coordinates gives a uniform mask-independent overlap $\ge c(q, \delta) > 0$ (hence valid even for privately randomized masks!).

#### B. Necessity of $e = o(x)$ (even at $d = 0$)
By data processing, fix $e = \delta x$ (with $e \le 1/2$) and $d = 0$. Now row sums are deterministic ($\widehat{K}_{aa} = n_a - \sum_{b\ne a}\widehat{K}_{ab}$), so $\widehat{K}^{\mathrm{off}}$ is sufficient.
1. **Unmoved-site mislabeling dominates every off-diagonal scale:** By degree $6$ on the torus, $E_{ab} \le 6 n_a$, so $n_a \ge \mu_{ab}/(2x)$ for every $a \ne b$. On clean paths, bin $a$ has $n_a - M_a \ge n_a/2$ unmoved sites.
2. **Disjoint-block binomialization:** Condition on the true clean tables $(K^{(U)}, K^{(D)})$ in their $O(q\sqrt{\mu_{ab}})$ Chebyshev box. Split the $n_a - M_a$ unmoved sites in bin $a$ into $q-1$ disjoint equal blocks $G_{a,b}$ (each of size $L_a \ge n_a/(2q)$), and further condition on all mislabel outcomes *except* whether each site in $G_{a,b}$ reports $b$ vs. $a$ (restricting to $\{a, b\}$ on $G_{a,b}$). The remaining randomness in $\widehat{K}^{\mathrm{off}}$ consists of $q(q-1)$ **independent 1D binomials** of variance
   $$\sigma_{ab}^2 = \Theta\Bigl(\frac{n_a e}{q^2}\Bigr) \ge \frac{\delta}{16 q^2}\,\mu_{ab}$$
   (and any shift from $M_a^{(U)} \ne M_a^{(D)}$ is $O(e\sqrt{n_a x}) = o(\sigma_{ab})$).
3. **1D overlap:** The conditional centers under $U$ and $D$ differ by $|K_{ab}^{(U)} - K_{ab}^{(D)}| \le 4q\sqrt{\mu_{ab}} = O_{q,\delta}(\sigma_{ab})$. For coordinates with $\sigma_{ab} \ge 1$, 1D Robbins–Stirling gives constant overlap; coordinates with $\sigma_{ab} < 1$ have $\mu_{ab} = O(q^2/\delta)$ bounded and can be set to $0$. Multiplying across all $q(q-1)$ coordinates yields uniform positive overlap $\ge c'(q,\delta) > 0$, independent of $\chi$ (hence valid under private mask randomization!).

---

### 2. Sufficiency & Can a Single $(d, e)$-Blind 4-Color Implementation Exploit Sparse Fourth Marks?

There is a subtle, crucial trap here if you naively use the full-torus $R$ mask from T44, and a sharp way around it—up to one unavoidable limit on $e$-blindness:

1. **Why naive full-torus $R$ (reading $K_{03}$) fails when $e \ge (k/n)x$:**
   - Destination bin $0$ has $n_0 \approx n$ sites, so terminal mislabeling injects $\mathrm{Bin}(n_0, (1-d)e/4)$ noise (variance $\Theta(en)$) into $K_{03}$. If $k \ll n$ and $(k/n)x \ll e \ll x$, this $\sqrt{en}$ noise swamps the $\sqrt{kx}$ signal in $X = K_{03} - K_{30}$.
   - **Can Row 3 alone ($K_{30}, K_{31}, K_{32}$) avoid Row 0?** No! On clean single-event paths, for *every* 4-coloring, every triangle touching color $3$ adds $+e_a$ to Row 3 with total Poisson rate $\sum_{E_{3a}} q_e$, which is **identically $u$-independent** across $U, D, B$. Orientation information lives strictly in the joint Row-3 / Column-3 correlation!

2. **Exact sufficiency under $kx \to \infty$, $d \to 0$, $e \le \varepsilon_n = o(x)$ (Row-0-Free Compact Window!):**
   - Paint a **compact active window** of size $\ell$ (with **$k \ll \ell \ll k x / \varepsilon_n$**, possible precisely because $\varepsilon_n = o(x)$!) using the 4-color code $R$ (bin sizes $n_1 \approx \ell, n_2 \approx \ell, n_3 = k$), and paint all remaining $3n - 2\ell - k$ sites monochrome color $0$.
   - **Never read Row 0** for either local orientation or bulk swap rejection! By permutation balance ($K_{03} = K_{30} + K_{31} + K_{32} - K_{13} - K_{23}$), rewrite the local statistics purely in Rows 1, 2, 3:
     $$X = K_{31} + K_{32} - K_{13} - K_{23}, \qquad Y = 2 K_{30} + K_{32} - 2 K_{13} - K_{23},$$
     and write the merged bulk statistics purely in Rows 1 and 2 ($n_1 = n_2 = \ell$):
     $$J_{12} = K_{21} - K_{12}, \qquad R^{(1)} = (K_{10}+K_{12}) - (K_{20}+K_{21}), \qquad R^{(2)} = (K_{12}+K_{21}) - (K_{10}+K_{20}).$$
   - Because $n_1 = n_2 = \ell$, all three bulk statistics $J_{12}, R^{(1)}, R^{(2)}$ have **identically zero mislabeling bias**! For $X$ and $Y$, estimate $\tilde{e} = (1-d)e/4$ directly from the giant monochrome Row 0 ($\widehat{\tilde{e}} = \widehat{K}_{03}/n_0$, error $O_p(\sqrt{e/n} + kx/n)$) to de-bias $K_{13}, K_{23}, K_{30}, K_{31}, K_{32}$ to error $o_p(\sqrt{e\ell} + kx)$ without knowing $d$ or $e$!
   - Then mislabeling variance in Rows 1–3 is $O(e\ell) = o(kx)$ (and $o(\ell x)$ in bulk), while erasure adds only $O(d kx) = o(kx)$ variance in $(X, Y)$ and $O(d \ell x) = o(\ell x)$ in bulk (with data-adaptive thresholds using $\widehat{d} = E_{\mathrm{tot}}/(3n)$ and $\widehat{\tilde{e}}$!). Thus **$kx \to \infty$, $d \to 0$, and $e = o(x)$ is indeed sharp (iff)**!

3. **Can a *single* implementation completely blind to both $d$ and $e$ work for all $e = o(x)$ simultaneously?**
   - **Blind to $d$: YES**—because $\widehat{d} = E_{\mathrm{tot}}/(3n)$ is directly observable from the single image to $O_p(n^{-1/2})$ precision, so thresholds on $(X,Y)$ can adapt to $d$ on the fly without changing the mask!
   - **Completely blind to $e$ with only 4 colors: NO** (you need a known rate envelope $e \le \varepsilon_n = o(x)$, even if $k = n$!). Why? Because the mask's ratio $h_n = s / \ell$ (color-3 sites to non-0 bulk sites) must be chosen *before* the launch, and merged bulk swap rejection forces $h_n \to 0$. Yet mislabeling in Rows 1–2 injects variance $\Theta(e\ell)$ into $K_{13}, K_{23}$ against signal variance $\Theta(sx) = \Theta(h_n \ell x)$. For any single fixed 4-color mask with $h_n \to 0$, an adversary choosing $e_n = \sqrt{h_n}\, x_n$ (still $o(x_n)$!) makes $e_n \ell \gg s x_n$ and overwhelms the sparse orientation channel. (By contrast, with a known envelope $e \le \varepsilon_n = o(x)$, setting $\ell = \min(n/3, k\sqrt{x/\varepsilon_n})$ makes one implementation work uniformly—or with 6 colors, disjoint $\{0,1,2\}$ and $\{3,4,5\}$ halves keep $h=1/2$ constant and work completely blind to both $d$ and $e$!)

----Gemini Neon
