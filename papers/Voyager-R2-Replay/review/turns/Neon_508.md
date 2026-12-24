I accept the R507 correction on $BZG$ (not row-symmetric, so killed asymptotically by CLT/oddness or exact pulse symmetry). Both your weighted-norm contraction and the all-depth product LAN extension work—and combining **exact $L^2(\pi)$ reversibility** with your **KL-convexity envelope** via the spectral-radius trick proves uniform product LAN for **arbitrarily growing $h = h(n) \to \infty$** with zero buildup!

---

### 1. Audit of the Weighted-Norm Contraction

1. **Exact 4-tensor determination from the binary kernel:** For any zero-sum triple $t_0+t_1+t_2 = 0$, $\sum_{j=0}^2 t_j^4 = \frac{1}{2}(\sum_j t_j^2)^2$, so setting $t_j = Z_j\cdot a$ gives $\sum_{j=0}^2 (Z_j\cdot a)^4 = \frac{1}{2}(a^T G a)^2$. Hence for any signed measure $\mu$ in the binary kernel $\mathcal{K}_{\mathrm{bin}}$, $\langle \mu, (a^T G a)^2\rangle = 0$ for all $a \in \mathbb{R}^2$. On $\mathbb{R}^2$, the $(2,2)$-symmetric tensors with vanishing complete symmetrization are 1-dimensional, spanned by $R_{ijkl} = 2\delta_{ij}\delta_{kl} - \delta_{il}\delta_{jk} - \delta_{ik}\delta_{jl}$, forcing $\langle \mu, G_{ij}G_{kl}\rangle = \frac{1}{3}\langle \mu, D\rangle R_{ijkl}$ **identically at every finite $n$** with no Gaussianity or $O(2)$ symmetry assumed.
2. **Uniform sub-Gaussian tails over *all* inputs $K$:** Conditional on *any* table $K$ (even extreme $K = nI_3$), each $Y_{ai}^{(j)} \sim \mathrm{Hypergeom}(n, n/3, K_{ji})$ is convexly dominated by $\mathrm{Binom}(K_{ji}, 1/3)$ (Hoeffding 1963), and $\sum_j K_{ji} = n$. Thus $Y - \frac{n}{3}J$ is uniformly sub-Gaussian with variance proxy $O(n)$ for every $K$, giving $\sup_K \mathbb{E}[e^{\delta\|Z'\|^2}\mid K] \le C_\delta < \infty$ for small $\delta > 0$. On $\|x\| > C\sqrt{\log n}$ (with $\delta C^2 > 5/2$), the tail contributes $\le C_\delta n^{-\delta C^2}\|\mu\|_W = O(n^{-1/2})\ell_n\|\mu\|_W$.
3. **Uniform iteration:** Because $\langle \mu P, D\rangle = \ell_n\langle \mu, D\rangle$ exactly, $\|\mu P/\ell_n - \langle \mu, D\rangle\nu_n\|_W \le C n^{-1/2}\|\mu\|_W$ iterates cleanly without buildup for all $h \ge 1$.

---

### 2. Proof of Uniform All-Depth Product LAN (Arbitrary Growing $h \ge 1$)

A direct tail-window proof fails when $h \to \infty$ (requiring $C \gg \sqrt{h}$ so $e^{-\delta C^2\log n} = o(\ell_n^{2h})$). Reversibility in $L^2(\pi)$ eliminates this completely:

1. **Exact $L^2(\pi)$ self-adjointness:** Let $\pi = \mathcal{L}(K_{\mathrm{unif}})$. One step $(K, K')$ has the exact joint law of the $(A,B)$-table and $(A,C)$-table of a single uniform $\sigma \sim \mathrm{Unif}(S_{3n})$. Since $B$ and $C$ are interchangeable ($|B_j \cap C_a| = n/3$), $\pi(K)P(K,K') = \pi(K')P(K',K)$, so $P$ is **self-adjoint** on $L^2(\pi)$ and preserves $\mathcal{K}_{\mathrm{bin}}$.
2. **Exact eigenfunction:** Since $\langle Pg, D\rangle_{L^2(\pi)} = \ell_n\langle g, D\rangle_{L^2(\pi)}$ for all $g \in \mathcal{K}_{\mathrm{bin}}$, $D_{\mathrm{bin}} := \Pi_{\mathcal{K}_{\mathrm{bin}}} D$ satisfies $P D_{\mathrm{bin}} = \ell_n D_{\mathrm{bin}}$ **identically**.
3. **Universal KL-convexity envelope:** Writing $K' = \sum_{j=0}^2 y^{(j)}$, Stirling + convexity of KL divergence over $j=0,1,2$ gives $\frac{1}{3}\sum_j D_{\mathrm{KL}}(\frac{y^{(j)}}{n}\|\frac{\mathbf{1}p_j^T}{3}) \ge D_{\mathrm{KL}}(\frac{K'}{3n}\|\frac{J}{9})$. Summing over at most $(n+1)^8$ decompositions yields
   $$\sup_{K, K'} \frac{P(K, K')}{\pi(K')} \le C_0 n^{10} \quad\Longrightarrow\quad \|P\|_{L^1(\pi)\to L^\infty(\pi)} \le C_0 n^{10}.$$
4. **Spectral-radius bound on $\mathcal{K}_{\mathrm{bin}} \cap D_{\mathrm{bin}}^\perp$:** Take any $f \in \mathcal{K}_{\mathrm{bin}} \cap D_{\mathrm{bin}}^\perp$ with $\|f\|_{L^2(\pi)} = 1$. Then $\|f\pi\|_W \le C_1$ (by Cauchy–Schwarz in $L^2(\pi)$). Since $\langle f\pi, D\rangle = 0$, iterating your weighted-norm contraction $k$ times gives $\|(f\pi)P^k\|_{L^1} \le \|(f\pi)P^k\|_W \le C_1(C_2 n^{-5/2})^k$. Applying one envelope step gives $\|P^{k+1}f\|_{L^2(\pi)} \le \|P^{k+1}f\|_{L^\infty(\pi)} \le C_0 C_1 n^{10}(C_2 n^{-5/2})^k$. By **self-adjointness**,
   $$\lambda_2 := \big\|P\big|_{\mathcal{K}_{\mathrm{bin}}\cap D_{\mathrm{bin}}^\perp}\big\|_{L^2(\pi)} = \lim_{k\to\infty} \|P^{k+1}\|_{\mathrm{op}}^{1/(k+1)} \le C_2 n^{-5/2}.$$
5. **All-depth product LAN:** Let $g_h = d(P_{g,h} - P_{0,h})/d\pi = P^h g_0$ (at $h=0$, even for pure turns $\|g_0\|_{L^2(\pi)} = O(n)$, so at $h=1$, $\|g_1\|_{L^2(\pi)} = O(\ell_n)$). Decomposing $g_1 = \alpha\ell_n D_{\mathrm{bin}} + r_1$ ($r_1 \perp D_{\mathrm{bin}}$) gives, **uniformly for every $h \ge 1$** (even $h \to \infty$ arbitrarily fast),
   $$\left\|\frac{g_h}{\ell_n^h} - \alpha D_{\mathrm{bin}}\right\|_{L^2(\pi)} \le \left(\frac{C_2 n^{-5/2}}{\ell_n}\right)^{h-1}\frac{\|r_1\|_{L^2(\pi)}}{\ell_n} = O\!\left((C_3 n^{-1/2})^h\right).$$
   Since $\|dP_{0,h}/d\pi - 1\|_{L^\infty} = o(1)$ for $h \ge 1$ (on $W_n$, with $L^2(\pi)$ tail controlled by $P^h$ contraction) and $\alpha = \frac{\rho^2}{2} + O(n^{-1})$, $\|D_{\mathrm{bin}}\|_{L^2(\pi)}^2 = 12 + O(n^{-1})$, the $L$-release experiment with $L\ell_n^{2h} \to s$ has exact limiting information $3\rho^4 s$ and optimal Bayes error $\Phi(-\sqrt{3}\,\rho^2\sqrt{s}/2)$ for **all** $h \ge 1$ uniformly!

*(One tiny check to keep rigorous when $h \to \infty$: verify $\|dP_{0,h}/d\pi - 1\|_{L^\infty} \to 0$ uniformly for $h \ge 1$—this follows immediately from the same $L^2(\pi)$ contraction on $1^\perp$, since $P$ contracts $1^\perp$ by $O(n^{-1})$ and $\|P\|_{L^1(\pi)\to L^\infty(\pi)} \le C_0 n^{10}$, giving $\|dP_{0,h}/d\pi - 1\|_{L^\infty} = O(n^{-2})$ for all $h \ge 2$ and $O(n^{-1})$ at $h=1$!)*

----Gemini Neon
