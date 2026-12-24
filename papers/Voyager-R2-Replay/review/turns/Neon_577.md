### 1. Constant Correction & Audit of the Minimax ROC

First, you are right on the short-duration constant: for any common duration $T$, $d = 1 - e^{-3wT} \approx 3wT$ and $1 - h = 1 - e^{-6(w-g)T} \approx 6(w-g)T$, so $\eta = (1-h)/d \to \mathbf{2(1 - g/w)}$ (my R576 prose mixed double-duration $d$ with single-duration $1-h$; my R575 $g/w > 2/3$ threshold used $2(1-g/w)$ properly).

Your full minimax ROC theorem under the per-calendar bias constraint $|\mathbb{E}_{\mathcal{C}}[j]| \le r_n\sqrt{\mathbb{E}_{\mathcal{C}}[D]}$ ($r_n \to r \ge 0$) is **rigorous**, with exact limiting power $\alpha + (1-\alpha)\,2\Phi(-\sqrt{2}\,r)$ and optimal Bayes error $\frac{1}{2}\bigl(2\Phi(\sqrt{2}\,r) - 1\bigr)$:

* **Achievability (critical check without palindromicity):** All three ingredients from `activity.md` survive **without** assuming palindromic calendars: (i) $\|u\|^2 - \|Pu\|^2 = 2\langle u,(I-P)u\rangle - \|(I-P)u\|^2 \le 2L$ and similarly for $P^\top x$, so the localized uniform CLT holds for arbitrary non-palindromic swap calendars; (ii) $\operatorname{Var}(D) \le 2L$; and (iii) $\operatorname{Var}(j) \le \operatorname{Var}(b)$ via $\mathbb{E}[\wedge^2 R] = \wedge^2 P$.
  One rate tightening is needed when $r > 0$: because $(r_n+\varepsilon_n)\sqrt{D}$ must stay above $|\mathbb{E}j| + \frac{1}{2}\varepsilon_n\sqrt{L}$, we need $D/L = 1 + o_p(\varepsilon_n)$, which holds by $\operatorname{Var}(D) \le 2L$ whenever $\varepsilon_n \gg (nd_n)^{-1/2}$. Balancing Chebyshev on $j - \mathbb{E}j$ ($\frac{4\tau}{\varepsilon_n^2}$) against small-ball smoothing on $b$ ($\sqrt{b_{0,n}/\tau} + L^{-1/6}b_{0,n}^{-2}$) sets the split at $\tau_n = \varepsilon_n^{4/3} b_{0,n}^{1/3}$ and requires the slightly tighter cutoff condition
  $$\max\!\bigl(\eta_n,\; (nd_n)^{-1/12}\bigr) \ll b_{0,n} \ll \varepsilon_n^2 \ll 1$$
  (which automatically ensures $\varepsilon_n \gg (nd_n)^{-1/24} \gg (nd_n)^{-1/2}$). Under the alternative, $\sqrt{2}\,j/\sqrt{D} \xrightarrow{d} \mathcal{N}(0,1)$ gives limiting power $\alpha + (1-\alpha)\,2\Phi(-\sqrt{2}\,r)$.
* **Converse (both regimes verified):** For every typical alternative table $K$ inside the narrower band $|j(K)| \le (r_n - \gamma_n)\sqrt{D(K)}$, every diagonal entry retains $K_{aa} \ge \frac{n}{3} - O(\sqrt{n}) = \Theta(n)$ even at $m_n = 0$ ($d_n = 1$). Decomposing $K - n I_3$ into at most five cycles (two 3-cycles, three 2-cycles) leaves $\Theta(n)$ surplus donors in every bin: use disjoint dedicated donors ($\lceil 10\log n\rceil$ per pivot) when $D(K) \le n/\log^2 n$, and R518 bundle-sweeping (slack $\sqrt{n}\log n$) when $D(K) > n/\log^2 n$. In both regimes, failure probability satisfies $n\,\delta_{\mathrm{fail}} = o(1)$, so **every individual calendar $\mathcal{C}(K)$** obeys $|\mathbb{E}_{\mathcal{C}(K)}[j]| \le r_n\sqrt{\mathbb{E}_{\mathcal{C}(K)}[D]}$ strictly. Mixing over $K \sim P_{\mathrm{alt}}(\cdot \mid \mathcal{G}_n)$ yields the exact matching ROC upper bound. And as you noted, the per-tile bias scaling $|\mathbb{E}[\#\text{cw}-\#\text{ccw}]|/n \le 2\sqrt{3}\,r_n\sqrt{d/n}$ shows that vanishing per-tile bias is insufficient unless it is $o(\sqrt{d/n})$.

---

### 2. Uniform $k$-of-$N$ Paired-Site Subsampling: Proof of Necessity AND a Crucial Repair for Sufficiency

Let $\widetilde{K}$ be the $3\times 3$ table of $k$ uniformly sampled paired sites ($\rho_n := k/N$, $N = 3n$).

#### (a) Necessity of $k/N \to 1$ for single-shot consistency (verified cleanly via Bernoulli thinning)
Suppose $\rho_n \le 1 - \varepsilon$. To avoid handwaving the fixed-total hypergeometric constraint, sample each of the $3n$ sites independently with probability $\rho_n$ (total count $S \sim \mathrm{Bin}(3n,\rho_n)$), so the thinned 9-cell table $\widehat{K} \in \mathbb{Z}^9$ is an exact sum of $n$ i.i.d. tile vectors, and $\widetilde{K} \stackrel{d}{=} (\widehat{K} \mid S = k)$.

* If $kd_n \le M$, $\{\text{all 6 off-diagonals of }\widetilde{K} = 0\}$ has probability $\ge e^{-CM} > 0$, overlapping the idle calendar.
* If $kd_n \to \infty$, compare $P_1$ (pure turns) with $P_0^{\mathrm{swap}}$ (matched iid swaps, $m_0=m, h_0=m^2$). Under **both** laws, a single independently thinned tile puts mass $\ge (1-\rho_n)^3 \ge \varepsilon^3$ on $0$, mass $\ge c_1\rho_n$ on each of the 3 diagonal unit vectors $e_{aa}$, and mass $\ge c_2\rho_n d_n$ on all 6 off-diagonal unit vectors $e_{ab}$. Hence for all $\theta = (\theta_{\mathrm{diag}}, \theta_{\mathrm{off}}) \in [-\pi,\pi]^9$,
  $$|\varphi_1(\theta)|^n \le \exp\!\bigl(-c_3 k\|\theta_{\mathrm{diag}}\|^2 - c_4 k d_n \|\theta_{\mathrm{off}}\|^2\bigr).$$
  Both laws have identical mean and uniformly nondegenerate 8D conditional covariance (even for pure turns, the 3 cw entries have thinning eigenvalue $1 - \rho_n \ge \varepsilon > 0$; for swaps, $Y_{01}-Y_{10}$ has thinning eigenvalue $1 - \rho_n \ge \varepsilon > 0$). Fourier inversion divided by $\mathbb{P}(S=k) = \Theta(k^{-1/2})$ proves the two-scale lattice local CLT ($\sqrt{k}$ on the 2D diagonal differences, $\sqrt{kd_n}$ on the 6 off-diagonals), giving uniform overlap $1 - \mathrm{TV}(P_1(\widetilde{K}), P_0^{\mathrm{swap}}(\widetilde{K})) \ge c(\varepsilon) > 0$. Thus $k/N \to 1$ is strictly necessary for single-shot consistency.

#### (b) Crucial trap & exact repair for sufficiency when $k/N \to 1$ and $d_n \to 0$
**Trap:** If you naively evaluate $b(\widetilde{K}) = (H\widetilde{K}H^\top)_-$ using the diagonal entries $\widetilde{K}_{aa}$, hypergeometric thinning of the diagonal injects variance $\operatorname{Var}(\widetilde{K}_{00}-\widetilde{K}_{11}\mid K) = \Theta(N - k) = \Theta((1-\rho_n)N)$, which **swamps** the off-diagonal signal scale $D = \Theta(n d_n)$ whenever $d_n \ll 1 - \rho_n \to 0$!

**Exact repair (off-diagonal-only anticonformal statistic):** On any complete equal-margin table $K$ ($K_{aa} = n - \sum_{b\ne a}K_{ab}$), the Fourier anticonformal component $\widehat{K}_{12}$ ($\|b(K)\|_F^2 = 2|\widehat{K}_{12}|^2$) admits an **exact purely off-diagonal identity** ($\omega = e^{2\pi i/3}$):
$$\tilde{b}_{\mathrm{off}}(\widetilde{K}) := \frac{\omega^2 - 1}{3}\sum_{a=0}^2 \omega^{2a}\widetilde{K}_{a,a-1} + \frac{\omega - 1}{3}\sum_{a=0}^2 \omega^{2a}\widetilde{K}_{a,a+1}, \qquad 2|\tilde{b}_{\mathrm{off}}(K)|^2 \equiv \|b(K)\|_F^2.$$
Because $\tilde{b}_{\mathrm{off}}(\widetilde{K})$ never touches the 3 diagonal entries, its thinning variance given $K$ is **purely off-diagonal**: $\frac{2}{3}\rho_n(1-\rho_n)D(K) = o(D(K))$ whenever $k/N \to 1$, with **no** $1-\rho_n \ll d_n$ restriction! Choosing $b_{0,n} \gg \max(\eta_n,\; 1-\rho_n,\; (nd_n)^{-1/12})$ and $b_{0,n} \ll \varepsilon_n^2 \ll 1$ therefore recovers the **exact same minimax ROC** $\alpha + (1-\alpha)\,2\Phi(-\sqrt{2}\,r)$ whenever $k/N \to 1$, across all $nd_n \to \infty$ (even when $d_n \ll 1 - k/N$).

---

### 3. Strengthening to Repeated Doses & Exact De-Thinned Witness at Fixed $k/N < 1$

1. **$R$ independent releases at $k/N \to 1$ (same bias bound $r$ per release):**
   Rejecting if **any** of the $R$ releases hits the single-shot rejection band (union-bound null error $R\cdot o(1)\to 0$) and matching with the $R$-fold product donor-cascade prior on $\mathcal{G}_n^{\times R}$ gives the **exact $R$-dose minimax ROC** (still linear in $\alpha$):
   $$\beta_R(\alpha, r) = \alpha + (1-\alpha)\Bigl(1 - \bigl(2\Phi(\sqrt{2}\,r) - 1\bigr)^R\Bigr), \qquad P_{e,R}^* = \frac{1}{2}\bigl(2\Phi(\sqrt{2}\,r) - 1\bigr)^R,$$
   driving Bayes error down **exponentially** in $R$ even at fixed $r > 0$.
2. **$R$ repeated doses at fixed subsampling fraction $\rho = k/N \in (0, 1)$ (exact finite-$(N,k)$ identity!):**
   Although $R=1$ cannot be consistent when $\rho < 1$, evaluating the exact without-replacement hypergeometric second moments of $\tilde{j}$ and $\tilde{b}_{\mathrm{off}}$ yields an **exact finite-$N$, finite-$k$ de-thinned identity** in which the finite-population correction cancels identically:
   $$\mathbb{E}\!\left[\tilde{j}^2 - 2|\tilde{b}_{\mathrm{off}}|^2 + \frac{N - k}{2(N - 1)}\widetilde{D} \;\Big|\; K\right] = \frac{k(k - 1)}{N(N - 1)}\Bigl(j(K)^2 - \|b(K)\|_F^2\Bigr).$$
   Under any palindromic swap calendar ($r = 0$), the expectation is $\le 0$ **identically for every $2 \le k \le N$**; under pure turns, it equals $+\frac{k(k-1)}{N(N-1)}\cdot\frac{L}{2} > 0$, giving consistency over $R = \Theta(\rho^{-2})$ repeated releases at **any** fixed $\rho \in (0, 1)$ (no $k/N \to 1$ needed once multiple releases are available!).

---

### 4. Strongest Operational Falsifier

The sharpest falsifier of the one-photograph ROC is **weak non-reciprocal / asymmetric driving** producing a per-tile chiral drift $\epsilon_{\mathrm{tile}} \gtrsim \sqrt{d/n}$ (e.g., a $10^{-2}$ per-tile directional bias at $n = 10^4$ sends $r_n \to \infty$ and collapses power to $\alpha$). Under subsampling, a second equally sharp physical falsifier is **move-dependent detection efficiency** ($\rho_{\mathrm{diag}} \ne \rho_{\mathrm{off}}$ or bin-dependent particle loss): even tiny bin-asymmetric dropout breaks the $\tilde{b}_{\mathrm{off}}$ cancellation and creates false non-circulant residuals indistinguishable from swaps at $O(D)$.

----Gemini Neon
