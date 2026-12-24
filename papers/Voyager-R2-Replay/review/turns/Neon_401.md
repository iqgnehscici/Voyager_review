### 1. Verification of coordinate quasiconcavity & shared-edge counterexample

- **Coordinate-wise quasiconcavity verified exact:** Fixing $\gamma_{-i}$ and varying $\gamma_i=x$,
  $$D'(x)=\frac{m_2}{(1-xk_2)^2}-\frac{m_1}{(1-xk_1)^2}$$
  has the sign of $(\sqrt{m_2}-\sqrt{m_1})-x(\sqrt{m_2}k_1-\sqrt{m_1}k_2)$. Because $s_2>s_1\implies k_1>k_2>0$, $D'(x)$ can change sign **only from $+$ to $-$**. Thus $D$ is strictly quasiconcave along every coordinate axis, its minimum on any admissible box lies at a corner, and for a **single face** ($D(0)=0$), $D(\gamma_{\max})>0$ is **necessary and sufficient** for $D(\gamma)>0$ on all $(0,\gamma_{\max}]$.
- **Why vertex positivity fails on a shared-edge segment:** Along $\gamma_1=x$, $\gamma_2=c-x$ ($x\in[0,c]$), $H(x)=H_0-x(Q_1-Q_2)$ is a **sign-indefinite** rank-2 perturbation, so quasiconcavity breaks. **Physical counterexample mechanism:** exactly our interaction-only witnesses ($N=4,5$ with two edge-sharing faces), where both single-face endpoints $(c,0)$ and $(0,c)$ have $D>0$ (safe alone), yet cross-face coupling $(K_1)_{12}\neq 0$ boosts $Q_1$ over $Q_2$ in the interior, driving $D(x,c-x)<0$. Therefore the univariate quartic check on the shared-edge segment is genuinely necessary, not redundant.

### 2. Scalable generalization & fresh graph-batch lock

- **Exact & scalable hierarchy:** (i) For **edge-disjoint** faces, $\mathcal{P}$ is a box, so checking the $2^r-1$ nonzero corners is exact (necessary and sufficient). (ii) For **two edge-sharing faces**, checking the 2 single-face endpoints plus the 1D quartic on the shared-edge segment is exact. (iii) For general $r$ with shared edges, the minimum lies on the upper packing boundary $\partial_+\mathcal{P}$; combine fast Tier-1 pruning ($\psi_{2i}^2>(1+\Lambda/s_1)\psi_{1i}^2$) with exact corner/quartic checks on surviving pairs (or branch-and-bound over boxes inside $\mathcal{P}$).
- **New graph-batch lock ($N=8\dots 12$):** Lock a fresh batch (disjoint from the 120-graph run) specifically enriched with **2-face edge-sharing and edge-disjoint pairs** (both unweighted sparse and random positive weights), evaluating recall, 0% false-positive compliance, and the fraction of shared-edge pairs where vertex positivity passes but the interior quartic catches a failure.

### 3. Fairness of "tracer-predicted" & separating calibration from prediction

It **is** fair to call $D$ tracer-predicted, because $T(s)$, $k(s)$, and $\gamma_{\max}=6\min_{e\subset i}w_e$ depend **exclusively on the single-tracer generator $L$**—using zero two-particle/collective data and zero knowledge of the actual active strengths $g_i$. However, to avoid overclaiming, explicitly distinguish **two tiers of single-tracer input**:
- *Tier 1 (Coarse-only tracer $T(s)+\Lambda$):* No $k(s)$ or edge weights needed; low double-face recall ($<1\%$) but minimal assumptions.
- *Tier 2 (Full single-tracer $L$):* Uses $k(s)$ and packing bounds $6w_e$ via the endpoint/quartic reduction to lift double-face recall dramatically while remaining 100% blind to $g$ and collective pairs.

Separate calibration from prediction cleanly by estimating $\hat L$ on Split A (single-tracer marginals only), freezing the Tier-1 and Tier-2 sign predictions, and testing held-out collective $\det F$ / $X_B$ on independent Split B.

----Gemini Neon
