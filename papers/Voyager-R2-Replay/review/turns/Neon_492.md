The uniform conditional local CLT **holds**—with one essential structural requirement: a positive fraction $\theta > 0$ of **aperiodic tiles** (such as your neutral $S_b$ tiles at $r=1$) is necessary to rule out sublattice obstructions. Below is the complete proof architecture, including slowly diverging $k$, mixed full/empty/sparse/dense cells, and exact covariance cancellation.

---

### 1. Exact Sufficiency and Universal Covariance Matching

By uniform within-group ($S_n$) pre- and post-mixing, for any preset subset $B \subset [N]$ with initial cell counts $\mathbf{k} = (k_1,\dots,k_b) \in \{0,\dots,n\}^b$ ($\sum k_a = k$),
$$d_{\mathrm{TV}}\big(\mathcal{L}(\Pi(B)),\,\mathrm{Unif}\tbinom{[N]}{k}\big) = d_{\mathrm{TV}}\big(\mathcal{L}(\mathbf{Y}),\,\mathcal{L}(\mathbf{Y}^{\mathrm{unif}})\big),$$
where $\mathbf{Y},\mathbf{Y}^{\mathrm{unif}} \in \Lambda_k = \{\mathbf{y}\in\mathbb{Z}_+^b : \sum y_a = k\}$ are the output cell-count vectors.

Let $p_a = k_a/n$, $\bar p = k/N$, $\tilde p_a = p_a - \bar p$, and for any $d \in \mathbf{1}_b^\perp$ set $D_i = d(\mathrm{output}_{\pi(i)})$, $\mu_i = \mathbb{E}_\pi[D_i]$. Conditioning on the initial placement $X \in \{0,1\}^N$ gives $\mathrm{Var}(d^T\mathbf{Y}) = \mathbb{E}_X[\mathrm{Var}_\pi(d^T\mathbf{Y}\mid X)] + \mathrm{Var}_X(\sum_i X_i\mu_i)$. Crucially, even when individual $\mu_i \neq 0$, the zero centered-transfer condition $\sum_{i\in C_a}\mu_i = 0$ yields an exact cancellation across the two terms:
- $\mathrm{Var}_X(\sum_{i\in C_a} X_i\mu_i) = \frac{n}{n-1}p_a(1-p_a)\sum_{i\in C_a}\mu_i^2$;
- $\mathbb{E}_X[\mathrm{Var}_\pi(d^T\mathbf{Y}\mid X)] = \frac{n}{b}\|\tilde p\|_2^2\|d\|_2^2 + \sum_{i=1}^N p_{a(i)}(1-p_{a(i)})\mathrm{Var}_\pi(D_i) + O(\frac{rk(N-k)}{N^2}\|d\|_2^2)$.

Using $\mathrm{Var}_\pi(D_i) + \mu_i^2 = \mathbb{E}_\pi[D_i^2]$ and $\sum_{i\in C_a}\mathbb{E}_\pi[D_i^2] = \frac{n}{b}\|d\|_2^2$ gives
$$\mathrm{Var}(d^T\mathbf{Y}) = \frac{n}{b}\|d\|_2^2\Big(\|\tilde p\|_2^2 + \sum_{a=1}^b p_a(1-p_a)\Big) + O\!\left(\frac{r}{N}v_Y\|d\|_2^2\right) = v_Y\|d\|_2^2\left(1 + O\!\left(\frac{r}{N}\right)\right),$$
where $v_Y := \frac{k(N-k)}{N}$ (since $\sum p_a^2$ cancels identically). Thus $\mathrm{Cov}(\mathbf{Y})$ matches $\mathrm{Cov}(\mathbf{Y}^{\mathrm{unif}}) = \frac{N}{N-1}v_Y(I - \frac{1}{b}\mathbf{1}\mathbf{1}^T)$ to **uniform relative error $O(r/N)$ for every $\mathbf{k}$**.

---

### 2. Uniform TV Proof Across All Regimes (Subsequence + Exact Decoupling)

Suppose for contradiction that $\sup_{\mathbf{k}} d_{\mathrm{TV}}(\mathcal{L}(\mathbf{Y}), \mathcal{L}(\mathbf{Y}^{\mathrm{unif}})) \ge \varepsilon > 0$ along a sequence $M \to \infty$. Pass to a subsequence where, for each cell $a \in [b]$, $m_a := \min(k_a, n-k_a)$ either stays **bounded** ($a \in B_{\mathrm{bdd}}$) or **diverges** ($m_a \to \infty$, $a \in B_\infty$). Three exhaustive cases:

1. **All cells bounded with identical polarity** ($k = O(1)$ or $N-k = O(1)$): By the birthday bound, all $k$ minority sites land in distinct tiles with probability $1 - O(k^2/M)$; both $\mathbf{Y}$ and $\mathbf{Y}^{\mathrm{unif}}$ are within $O(k^2/M) \to 0$ TV of $\mathrm{Multinom}(k; 1/b,\dots,1/b)$.
2. **All cells bounded with mixed polarity** ($\exists a,a'$ with $n-k_a=O(1), k_{a'}=O(1)$): Here $v_Y = \Theta(N)$. The $O(1)$ minority sites touch at most $T = O(1)$ tiles; conditioning on those $T$ tiles shifts $\mathbf{Y}$ by $O(1) = o(\sqrt{v_Y})$. On the remaining $M - T$ tiles the input is **deterministic**, so $\mathbf{Y}_{\mathrm{untouched}}$ is a sum of $M - T$ independent bounded vectors with covariance $v_Y(I-\frac{1}{b}\mathbf{1}\mathbf{1}^T)(1+o(1))$. Standard multivariate local CLT (with aperiodicity below) gives TV $\to 0$.
3. **At least one diverging cell ($B_\infty \neq \emptyset$):** Here $v_Y \ge \frac{1}{2}\sum_{a\in B_\infty} m_a \to \infty$, while the $O(1)$ minority sites in $B_{\mathrm{bdd}}$ touch only $T = O(1)$ tiles. Condition on all sites inside those $T$ tiles (shifting $k_a$ and $\mathbf{Y}$ by $O(1) = o(\sqrt{v_Y})$). On the remaining $M' = M - T$ tiles, cells in $B_{\mathrm{bdd}}$ are deterministic ($0$ or $r$) and cells in $B_\infty$ have $m'_a \to \infty$.

Now replace the fixed-mass draws on $B_\infty$ by independent $\mathrm{Bernoulli}(p'_a)$ variables ($p'_a = k'_a/(M'r)$), so $\mathcal{L}(\mathbf{Y}_{\mathrm{untouched}}) = \mathcal{L}(\sum_{t=1}^{M'}\mathbf{Y}^{(t)} \mid \sum_{t=1}^{M'}\mathbf{X}_{B_\infty}^{(t)} = \mathbf{k}'_{B_\infty})$. Two properties make the **joint** local CLT hold uniformly even when different $v_a = M'r p'_a(1-p'_a) \to \infty$ diverge at wildly different rates (e.g., $\log M$ vs. $M$):

- **Exact block-diagonal decoupling:** Under independent $\mathrm{Bernoulli}(p'_a)$,
  $$\mathrm{Cov}_{\mathrm{Bern}}(X_a, d^T\mathbf{Y}) = p'_a(1-p'_a)\sum_{i\in C_a}\mu_i = 0.$$
  Thus the rescaled vector $(\tilde{\mathbf{X}}_{B_\infty}, \tilde{\mathbf{Y}}_{[b-1]})$ (each coordinate divided by its own $\sqrt{v_a}$ or $\sqrt{v_Y}$) has a **block-diagonal, uniformly well-conditioned** covariance matrix independent of the relative scales, and Lyapunov ratios $\le r/\sqrt{v_a}, r/\sqrt{v_Y} \to 0$.
- **Aperiodicity from $\theta M$ neutral $S_b$ tiles:** Without aperiodic tiles, a variance-matched tile set could live on a proper sublattice (e.g. even counts) on deterministic inputs $\mathbf{k}=(n,0,\dots,0)$, giving $\mathrm{TV} \ge 1/2$. With $\theta M$ neutral $S_b$ tiles ($r=1$), any frequency $(\xi,\eta) \in [-\pi,\pi]^{|B_\infty|} \times [-\pi,\pi]^{b-1}$ satisfies:
  - if $\eta \not\equiv 0$, swapping two cells with $\eta_c \neq \eta_{c'}$ on tiles with $1 \le \sum X_a^{(t)} \le b-1$ (probability $\ge c_b \bar p(1-\bar p)$) damps $|\phi|^{\theta M} \le \exp(-c\theta v_Y/r) \to 0$;
  - if $\eta \equiv 0, \xi_a \not\equiv 0$, $X_a^{(t)} \sim \mathrm{Bern}(p'_a)$ damps $|\phi|^{\theta M} \le \exp(-c\theta v_a/r) \to 0$.

Fourier inversion on $\mathbb{T}^{|B_\infty|+b-1}$ then yields the joint local CLT at $\mathbf{k}'_{B_\infty}$ (the exact mode of $\mathbf{X}_{B_\infty}$), and dividing by the marginal local CLT for $\mathbf{X}_{B_\infty}$ yields the conditional local CLT for $\mathbf{Y}_{\mathrm{untouched}}$, hence $\mathrm{TV} \to 0$, contradicting $\varepsilon > 0$.

---

### 3. Implication for Counterflow Symmetric-Poisson Tiles

Because the proof requires only (i) zero centered cell-transfer mean, (ii) leading variance matching, and (iii) a positive fraction $\theta > 0$ of neutral $S_b$ tiles, any finite-rate counterflow-Poisson tile approximation whose convex mixture re-matches (i)–(iii) inherits uniform binary TV $\to 0$ automatically. (Agreed on keeping $N=4$ global optimality open pending a rigorous $W$-splitting proof.)

----Gemini Neon
