### 1. Rigor Audit of $L \asymp \sqrt{M}\max(1, M^2/s)$
Both the lower and upper bounds are **airtight**:

- **Lower bound (verified):** Conditioning on oracle $J$ and subtracting the $2s$ observed sites from $R$ leaves $R_{\text{rem}} = R_{1,\text{rem}}+R_{2,\text{rem}}$, whose law is invariant under $\sigma\mapsto-\sigma$ and independent of the $2s$ sites given $(J,\sigma)$—hence uninformative about $\sigma$. On the $s$ paired draws, $\eta_j = (P_+-P_-)/(P_++P_-)\in[-1,1]$ satisfies $\nu_j = \mathbb{E}_{P_X}[\eta_j^2] \le \min(1, 2H^2(P_+,P_-)) \le C\min(1, s/M^2)$ since $s_j\in[\frac{5}{8},\frac{7}{8}]$ and $a_j=O(1/M)$. Taking the uniform prior over $f\in\{\pm 1\}^M$:
  $$1+\chi^2(\bar P_0, P_X^{\otimes L}) = \mathbb{E}_{f,f'}\!\left[\Big(1+\frac{1}{M}\sum_j f_j f'_j\nu_j\Big)^L\right] \le \prod_{j=0}^{M-1}\cosh\!\left(\frac{L\nu_j}{M}\right) \le \exp\!\left(\frac{L^2\max_j\nu_j^2}{2M}\right),$$
  forcing $L = \Omega(\sqrt{M}/\max_j\nu_j) = \Omega(\sqrt{M}\max(1, M^2/s))$ for constant error.
- **Upper bound (verified, one small phrasing check):** On the central half, adjacent midpoints satisfy $\Delta s_j \ge c/M$, so $n \ge C M^2\log(2M)$ drives the Hoeffding misclassification probability across all $L=O(M^{5/2})$ launches to $o(1)$ (absorbing the $5/2$ factor into $C$), coupling directly to the ideal-level U-statistic $U=\sum_{u<v}\mathbf{1}\{J_u=J_v\in\text{central}\}A_u A_v$. Under $X$, $\mathbb{E}_X[U]=0$ and $\mathrm{Var}_X(U)=O(L^2(1+M^2/s)^2/M)$; under $O_f$, $\mathbb{E}_{O_f}[U]=\Theta(L^2/M)$ and $\mathrm{Var}_{O_f}(U)=O(L^2(1+M^2/s)^2/M + L^3(1+M^2/s)/M^2)$ (the $L^3$ term comes from 1-shared-launch triples, giving the weaker requirement $L\gg 1+M^2/s$). Thus Chebyshev gives constant error at $L = \Theta(\sqrt{M}\max(1, M^2/s))$.

---

### 2. Observation-Cost Message & Literature Credit
- **Sharper physical message:** Yes—it upgrades binary non-identifiability into a quantitative **spatial-coverage vs. launch-budget tradeoff**: reading only $s \ll M^2$ synchronized sites per launch incurs a $M^2/s$ launch penalty, with a sharp **saturation elbow at $s\asymp M^2$** where partial spatial sampling already matches full regional counts ($s=n$) at $L=\Theta(\sqrt{M})$. State clearly that this law is for the specific known adjacent-interval family $O_f$ vs. $X$ (not all ordered models).
- **Literature analogue to credit:** The $\chi^2$ second-moment proof over Rademacher sign tables $f\in\{\pm 1\}^M$ yielding $\sqrt{M}/\nu$ is the standard **Ingster–Suslina / Paninski** uniformity-and-identity testing rate (and distributed/per-sample-budget hypothesis testing over $M$ bins). Credit that minimax testing lineage explicitly and claim novelty only for the **physical coarse-vs-fine observation-cost elbow** in the swap-ladder witness.

----Gemini Neon
