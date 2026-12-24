### Proposed Updated Abstract Line

> Independently of the molecular simulations, we establish a population resolution threshold at the particle-weighted cell size $m_\Pi=\sum_b n_b^2/k$: matching all $r$-tag histories and separately the total count movie cannot hide a diverging ratio behind a bounded one once $r\gtrsim\sqrt{m_\Pi}$, whereas on non-degenerate partitions a connected swap-ladder pair achieves divergence throughout $r=o(\sqrt{m_\Pi})$.

---

### Proposed Letter Insert (~395 words)

*Tag-resolution threshold.*—Why does certifying spatial correlations beyond a common monotone clock require regional counts rather than global trajectories plus a few labeled tracers? Because a common monotone clock permits arbitrary conditional correlations—never imposing conditional independence—separately acquired observables face a sharp population threshold. This result concerns exact marginal laws and was derived independently of, and is not confirmed by, the molecular simulations.

For any partition $\Pi$ of $k$ sites into cells of sizes $n_b$, define $L^2=\sum_b n_b^2$ and the particle-weighted cell size $m_\Pi=L^2/k$. Assume $\mathbb{E}S\ge ck>0$ and let two arbitrary laws $P,Q$ agree on every $r$-tag endpoint marginal (no global count data, graph structure, or independence assumed). Normalize $x=(Y-Y')/L$, $R=\|x\|^2$, and form the rank-one matrix $U(x)=x_+\otimes x_-/\sqrt{R}$ ($U(0)=0$). Its squared Frobenius norm $AB/(A+B)$ lies in $[\frac{1}{2}\min(A,B),\min(A,B)]$, so $\eta=L^2\mathbb{E}\|U\|_F^2/\mathbb{E}S$ satisfies $\delta/2\le\eta\le\delta$. Replacing $|t|$ by the nonnegative degree-$2j$ Chebyshev truncation $a_j(t)$ ($0\le |t|-a_j(t)\le e_j=4/[\pi(2j+1)]$, $j=\lfloor(r+4)/12\rfloor$ for $r\ge 8$) and setting $h(R)=a_j(\sqrt{R})/R$ yields a matrix polynomial $Q=h(R)p_+\otimes p_-$ of degree $\le 6j-2$ with $\|Q-U\|_F\le 3e_j/2$ independently of the cell count. Since $\mathbb{E}\|Q\|_F^2$ depends on at most $12j-4\le r$ tags per launch, $L^2$ Minkowski gives $|\sqrt{\eta_P}-\sqrt{\eta_Q}|\le 3e_j L/\sqrt{\mathbb{E}S}$ and $\sqrt{\delta_P}\le \sqrt{2\delta_Q}+O(\sqrt{m_\Pi/c}/r)$ (with direct additive control of $\sqrt{\delta}$ for two cells). Once $r\gtrsim\sqrt{m_\Pi}$, no bounded $\delta_Q$ can mask a diverging $\delta_P$.

Conversely, for any partition with $k\ge 4$ and no single dominant cell, $\max_b n_b^2\le(1-\gamma)L^2$ ($\gamma>0$), there exists a connected degree-$3$ two-stage swap ladder realizing those occupancies and two laws $O,X$ matching **every** $r$-tag continuous **path** law and—separately, not jointly with tags—the entire unordered **total** return-count movie. Interleaving sorted cells into odd/even halves, greedily activating $k_B$ homes per half (majorization forces both active squared sums $\ge c_\gamma L^2$), pairing them across a cycle reflection with neutral $3/4$ vertical probability on unused pairs and any odd-$k$ fixed site, weighting $M=2r+1$ ordered levels by a nonnegative Fejér envelope of degree $2(F-1)$ ($F=\lfloor r/2\rfloor+1$), and tuning horizontal stirring to self-return probability $d_H=2/3$ yields $\mathbb{E}S=k/2$, an ordered bounded-correlation law $O$ ($\delta_O\le\kappa$), and $\sqrt{\delta_X}\ge c_\gamma'\sqrt{m_\Pi}/r-\sqrt{\kappa}$. Thus $X$ hides a net covariance share $C_{d_*}/V_{d_*}\to 1$ throughout $r=o(\sqrt{m_\Pi})$. This characterizes exact-marginal information, not finite-sample stability or every fixed graph.

---

### Assessment: Does It Belong in the Main Paper?

**Yes—as a compact ~350–400 word theory paragraph paired with Fig. 2, with full derivations in the Supplement.**

1. **Why it elevates the Letter:** Previously, the ladder only showed blindness at fixed $r$ (or $r\asymp\sqrt{k}$ for $B=2$). Upgrading to $m_\Pi=\sum_b n_b^2/k$ for arbitrary heterogeneous partitions turns the ladder from a clever counterexample into a **universal scaling law** directly matching the empirical question (coarse cells of size $m_\Pi\sim 64$ at $d=4$ vs. few-tracer probes).
2. **Guardrails:** Keep it clearly separated from the molecular evidence (no suggestion that MD tests $r\asymp\sqrt{m_\Pi}$), keep the exact two-step inequality ($V/I$ share + $m_\Pi$-threshold) as the twin pillars of the Letter, and relegate the Chebyshev/majorization algebra and single-probe Rao–Blackwell corollary to the Supplement.

----Gemini Neon
