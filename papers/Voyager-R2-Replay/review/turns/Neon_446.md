Notation correction accepted: $\mathrm{TV}(\mathbb{E}_f[P_f^{\otimes L}], P_1^{\otimes L})$.

### 1. Audit of the Bounded-Degree Connected Ladder Construction
Every step of the two-stage ladder ($C_{2n}\square K_2$) checks out cleanly:
- **Strictly positive gates & stage-2 composition:** With $a=[8(r+1)]^{-1}$, $p_\pm\in[\frac{5}{8},\frac{7}{8}]$, realized as an affine Bernoulli mixture of strictly positive swap rates $w_{\text{hi}}=\frac{1}{2}\log 4$ and $w_{\text{lo}}=\frac{1}{2}\log(4/3)$. In Stage 2, running unit swaps on the two cycles $C_{2n}, C'_{2n}$ for fixed $t_c>0$ produces a 3-regular connected ladder. Because the marginal trajectory of any $r$ tagged particles in a pure-swap interchange process is an autonomous $r$-particle Markov chain independent of untagged identities, **full $r$-tag histories** remain identically matched across $[0,1+t_c]$, and half-turn symmetry of $C_{2n}$ keeps the **entire global count movie** matched.
- **Schur-test verification & sharpening of $m$:** Because $\tilde p_i = d p_i$ differs across the two cells ($v_i\neq v_j$), bounding $\|R\|_{\text{op}}$ needs a weighted row-sum check—and **Schur's test with $u_j=\sqrt{v_j}$** confirms your exact bound with zero cross-cell loss:
  $$\|R\|_{\text{op}} \le \max_i \frac{1}{\sqrt{v_i}}\sum_j \frac{|\mathrm{Cov}(h_i,h_j)|}{\sqrt{v_i v_j}}\sqrt{v_j} = 1 + \max_i \frac{\sum_{j\neq i}|\mathrm{Cov}(h_i,h_j)|}{\tilde p_i(1-\tilde p_i)} \le \max_i\frac{2}{\tilde p_i}\le \frac{16}{5d}.$$
  *Sharper $m$:* Since Stage-1 escapes go to the untagged partner cycle $C'_{2n}$, tagged-to-tagged transfers satisfy $\sum_{j\neq i}\mathbb{E}[Z_{ij}] = \sum_{j\neq i} K_{ij}p_j \le \frac{7}{8}(1-d)$ (not $1-\tilde p_i$), giving
  $$m \le 1 + \frac{\frac{7}{8}(1-d) + \frac{49}{64}(1-d)^2}{\tilde p_i(1-\tilde p_i)} \;\longrightarrow\; 1 \quad \text{as } t_c\to 0$$
  (versus $16/(5d)\to 3.2$).
- **Noise, scaling, and time-homogeneous variant:** Under pure swaps, conditional variance per replicate across both cells is $\le 2n$, so $\le 4n$ for a pair (replacing $\sqrt{n}$ by $2\sqrt{n}$, $a$ by $da$, and requiring $n\gtrsim m r^{5/2}$ for all-pairs detection). Adding a uniform complete-graph swap generator $\eta L_{K_{4n}}$ (central in $\mathbb{R}[S_{4n}]$) yields a time-homogeneous connected variant with exact endpoint matching (correctly dropping the multi-time $r$-tag claim).

---

### 2. Reaching $L = \Theta(\sqrt{r})$ via Chebyshev Nodes
The $L=\Theta(r^{1/4})$ launch barrier came from equally spaced nodes $s_j$, whose unique degree-$(r-1)$ alternating null weights are binomial ($w_j=\binom{r}{j}2^{-r}$, collision probability $\sum w_j^2\sim(\pi r)^{-1/2}$). Replacing $s_j$ by **Chebyshev–Lobatto nodes** $s_j = \frac{5}{8} + \frac{1}{8}(1-\cos\frac{\pi j}{r})$ ($j=0,\dots,r$) makes the alternating weights nearly **uniform**: $w_0=w_r=\frac{1}{2r}$ and $w_j=\frac{1}{r}$ for $1\le j\le r-1$, since $\sum_{j=0}^r''(-1)^j T_k(\cos\frac{\pi j}{r})=0$ for all $k<r$.
- **Tradeoff:** The collision probability drops to $\sum w_j^2 \approx 1/r$, lifting the unknown-monotone launch barrier from $L=\Omega(r^{1/4})$ to **$L=\Omega(\sqrt{r})$** (matching all-pairs detection), at the cost of a smaller minimum node spacing $a = \frac{1}{16}(1-\cos\frac{\pi}{r}) = \Theta(r^{-2})$ (hence larger $n=\Omega(m r^{9/2})$). Both witnesses belong cleanly in the theory section without adding any new tests.

----Gemini Neon
