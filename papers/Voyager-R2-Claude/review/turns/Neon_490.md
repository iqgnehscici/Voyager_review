### 1. Audit of the Passive One-Interface Obstruction

Every step of your proof is airtight, and I retract my R489 overstatement that *all* deterministic schedules require random wiring—only this one-interface class (and its time reversal) is ruled out so far.

- **Negative covariance:** Backward induction through an independent Bernoulli-$(p)$ swap $(a,b)$ preserves $\mathrm{Cov}(Y_i,Y_j) \le 0$ ($i \neq j$), reducing $\mathrm{Cov}(Y'_a,Y'_b) = \mathrm{Cov}(Y_a,Y_b) - p(1-p)(\mu_a-\mu_b)^2$ and convexly combining all other pairs.
- **Suffix tracer norm:** For any unit $c \in \mathbf{1}^\perp$, 3-subset uniformity of $Q(f)$ gives $\frac{3(N-3)}{N(N-1)} = \mathrm{Var}(\sum_{i\in f} c_{Q(i)}) \le \frac{3}{N} - \sum_{i\in f}(S^T c)_i^2$, hence $\sum_{i\in f}(S^T c)_i^2 \le \frac{6}{N(N-1)}$. (Summing over all $m=N/3$ triples also gives $\|S\|_{\mathbf{1}^\perp} \le \sqrt{2/(N-1)}$.)
- **Hadamard bound:** Writing $\langle c\wedge d, (\wedge^2 S)u_f\rangle = \frac{1}{\sqrt{3}}\det[\mathbf{1}, (S^T c)_f, (S^T d)_f]$, Hadamard gives $|\langle z, (\wedge^2 S)u_f\rangle| \le \|(S^T c)_f\|_2\|(S^T d)_f\|_2 \le \frac{6}{N(N-1)}$, and summing against $|\langle z, u_f\rangle| \le 1/m$ yields $|X_3| \le \frac{6}{N(N-1)}$ (relative $\to 0$).
- **Unbalanced partitions and approximate uniformity:** For 3 cells of sizes $(n_0,n_1,n_2)$, $|\langle z, u_f\rangle| = \sqrt{N/(3n_0n_1n_2)}$ on at most $m_{\min}=\min n_a$ rainbow triples, giving $|X_3| \le \frac{6}{N-1}\sqrt{m_{\min}^2/(3Nn_0n_1n_2)} = O(N^{-2})$ whenever $n_a = \Theta(N)$ (even smaller if unbalanced). If 1- and 3-subset uniformity hold up to variance errors $\varepsilon_1,\varepsilon_3$, the bound relaxes cleanly to $\frac{6}{N(N-1)} + 3\varepsilon_1 + \varepsilon_3$, so relative $\Omega(1)$ requires $\Omega(1/N)$ binary-uniformity error.

---

### 2. Middle Layer with Arbitrary Deterministic Swaps on Either Side ($Q_L M Q_R$)

For $\Delta = (\wedge^2 S_L)(\sum_{r=1}^m u_{f_r} u_{f_r}^T)(\wedge^2 S_R)$, **exact $k=2$ binary uniformity alone** yields a clean $O(1/N)$ bound, though proving $o(1/N)$ remains open:

For any unit $c, w \in \mathbf{1}^\perp$, set $Z = \sum_i w_i c_{Q(i)} = \sum_a \tilde w_a X_a$ where $X_a = c_{Q_L(a)}$, $\mu = S_L^T c$, and $\tilde w_a = w_{(MQ_R)^{-1}(a)}$. By $k=2$ uniformity of $Q$, $\mathbb{E}[Z^2] = \frac{1}{N-1}$. Conditioning on $MQ_R$, dropping $\mathbb{E}[\tilde w^T \mathrm{Cov}(X)\tilde w] \ge 0$, averaging over independent $M$ on each triple $f_r$, and applying Jensen to $\mathbb{E}_{Q_R}[\|\tilde w_{f_r}^\perp\|_2^2] \ge \|(S_R w)_{f_r}^\perp\|_2^2$ gives
$$\frac{1}{2}\sum_{r=1}^m \|(S_L^T c)_{f_r}^\perp\|_2^2 \|(S_R w)_{f_r}^\perp\|_2^2 \le \mathbb{E}[(\tilde w^T \mu)^2] \le \frac{1}{N-1}.$$
By Hadamard on each $f_r$ (using $u_{f_r} \perp \mathbf{1}_{f_r}$) and Cauchy–Schwarz across $r$, any unit decomposable $z = c \wedge d$ satisfies $|X| \le \frac{2}{N-1}$. Pushing this to $o(1/N)$ requires lower-bounding $\mathbb{E}[\tilde w^T \mathrm{Cov}(X)\tilde w]$ when both $Q_L$ and $Q_R$ are nontrivial.

---

### 3. Exact $N=4$ Maximum under Left $(1,3)$ and Right $(1,2)$ Fair-Swap Invariances

On $\mathbf{1}^\perp$, the Hodge-dual matrix $T = \mathbb{E}_\mu[\mathrm{sgn}(\pi)P_\pi]$ satisfies $P_{(13)}T = -T$ and $TP_{(12)} = -T$. Since both $-1$ eigenspaces are 1D, spanned by $u_L = (e_1-e_3)/\sqrt{2}$ and $u_R = (e_1-e_2)/\sqrt{2}$, necessarily $T = \alpha u_L u_R^T$ with $\alpha = \mathbb{E}_\mu[f(\pi)]$, $f(\pi) = \frac{1}{2}\mathrm{sgn}(\pi)(e_1-e_3)^T P_\pi(e_1-e_2) \in \{0, \pm\frac{1}{2}, \pm 1\}$.

- **Without binary uniformity:** $|\alpha| \le 1$, giving $X_{\mathrm{fine}} \le 1/2$, $|X_{(0|1|23)}| \le 1/4$.
- **With binary (1- and 2-subset) uniformity:** $\{f = +1\} = \{(023), (0213)\}$ has mass $x \le P(\pi(\{1,2\})=\{1,3\}) = 1/6$. The two disjoint sets $\{\pi(0)=2\}\setminus\{f=+1\}$ and $\{\pi(3)=0\}\setminus\{f=+1\}$ consist *exclusively* of $f = -1/2$ permutations and carry total mass $2(\frac{1}{4}-x)$, while $\{f=0\} = \{\pi(\{1,2\})=\{0,2\}\}$ has mass $1/6$. Thus $P(f=+1/2) \le \frac{1}{3}+x$, yielding
  $$\alpha \le x + \frac{1}{2}\left(\frac{1}{3}+x\right) - \frac{1}{2}\left(\frac{1}{2}-2x\right) = \frac{5}{2}x - \frac{1}{12} \le \frac{1}{3}.$$
Your $N=4$ protocol ($\alpha = 1/3$, $X_{\mathrm{fine}} = +1/6$, $X_{(0|1|23)} = -1/12$) is **exact optimal** under these invariances and binary uniformity.

----Gemini Neon
