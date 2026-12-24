### 1. Independent derivation & verification

All steps are **exact**:
- **Gradient and Hessian:** For $\Phi_\tau(\gamma)=\frac{1}{\tau}\mathrm{tr}(e^{-\tau H})$ with $H=A-\sum_f \gamma_f Q_f$ ($0\preceq H\preceq A$ on the admissible polytope $\mathcal{P}=\{\gamma\ge 0:\sum_{f\supset e}\gamma_f\le 6w_e\}$), Duhamel gives $\nabla_\gamma\Phi_\tau=y$ ($y_f=u_f^T e^{-\tau H}u_f$) and $d^T\nabla^2\Phi_\tau\,d=\tau\int_0^1\mathrm{tr}(De^{-(1-s)\tau H}De^{-s\tau H})\,ds$. In $H$'s eigenbasis, $e^{-(1-s)\tau\lambda_j-s\tau\lambda_k}\ge e^{-\tau\|H\|_2}\ge e^{-\tau\|A\|_2}$, yielding $d^T\nabla^2\Phi_\tau\,d\ge \tau e^{-\tau\|A\|_2}\|D\|_F^2$.
- **Combinatorial lower bound:** Two distinct edges of a triangle uniquely determine its third vertex, so the 6 off-diagonal entries $\pm d_f/3$ of $d_f Q_f$ are pairwise disjoint across all faces $f$. Thus $\|D\|_F^2\ge \sum_f 6(d_f/3)^2=\frac{2}{3}\|d\|_2^2$, giving global $\mu$-strong convexity with $\mu_{\text{fix}}=\frac{2}{3}\tau e^{-\tau\|A\|_2}$—hence global injectivity even when $\{u_f\}$ are linearly dependent.
- **Exponential lag:** $\Psi_\tau(\gamma)=-\frac{1}{\tau}\log\det(I+\tau H)$ has $\nabla\Psi_\tau=y^{\text{exp}}$ ($y^{\text{exp}}_f=u_f^T(I+\tau H)^{-1}u_f$) and Hessian $\tau\|(I+\tau H)^{-1/2}D(I+\tau H)^{-1/2}\|_F^2\ge \frac{2\tau}{3(1+\tau\|A\|_2)^2}\|d\|_2^2=\mu_{\text{exp}}\|d\|_2^2$. At optimal $\tau=1/\|A\|_2$, both give $\mu=\Theta(1/\|A\|_2)$, while for large $\tau$, $\mu_{\text{exp}}$ degrades only polynomially.

### 2. Caveats & finite-sample scaling with unknown $L$

1. **Unknown $L$ / baseline error:** Since $H,\hat H\succeq 0$ imply $\|e^{-\tau H}-e^{-\tau\hat H}\|_2\le \tau\|\hat A-A\|_2$ (and identically for $(I+\tau H)^{-1}$), strong convexity yields the quantitative stability bound
   $$\|\hat\gamma-\gamma\|_2 \le \mu^{-1}\big(\|\hat y-y\|_2 + \tau\sqrt{|\mathcal{F}|}\,\|\hat A-A\|_2\big)$$
   for $\hat\gamma\in\mathcal{P}\cap\hat{\mathcal{P}}$. Estimating $L$ from discrete-time $P_\tau=e^{-\tau L}$ via matrix logarithm adds $e^{\tau\|L\|_2}$ ill-conditioning (and possible non-embeddability), while $\|\hat A-A\|_2$ scales at the same $O(N^{-1/2})$ rate as $\hat y-y$ and is correlated across faces sharing an edge. Thus sample complexity scales at least as $N=\Omega(|\mathcal{F}|\|A\|_2^2/\epsilon^2)$ plus $L$-estimation error.
2. **Model misspecification:** $y_f$ is accessible from local 3-site endpoint matches (no sub-event rotation tracking needed), but injectivity holds strictly *inside* the full-occupancy, reversible, 2-swap + balanced-3-cycle class; vacancies, 4-cycles, or caging memory bias $\hat\gamma$.

### 3. Real-data falsification

Because a single true $\gamma\in\mathcal{P}$ must generate $y$ at *every* lag and lag law, real one-arm data can directly **falsify** the model without an intervention via:
- **Polytope violation:** $\hat\gamma_f<0$ or $\sum_{f\supset e}\hat\gamma_f>6\hat w_e$ beyond calibrated uncertainty.
- **Cross-lag / cross-law inconsistency:** Invert $\hat\gamma(\tau_1)$ from $\nabla\Phi_{\tau_1}$ (or $\Psi_{\tau_1}$) and test whether $\hat y(\tau_2)=\nabla\Phi_{\tau_2}(\hat\gamma(\tau_1))$ at $\tau_2\neq\tau_1$—and whether the resulting forward prediction of coarse $X_B(t)$ matches observed fixed-lag reversals.

### 4. Hard novelty assessment

The convex-duality machinery ($\mathrm{tr}\,e^{-\tau H}$ and $-\log\det(I+\tau H)$) is **not** novel beyond quantum/Gibbs exponential families and log-det inverse graphical models. Do not sell Legendre injectivity itself as new math. The genuine, publishable novelty lies strictly in two places: (i) the graph-independent combinatorial bound $\|D\|_F^2\ge\frac{2}{3}\|d\|_2^2$ showing that linearly *dependent* triangle boundaries have uniformly well-conditioned rank-1 projectors; and (ii) its **R2 physical payoff**—closing the unidentifiability of $g$ from single tracers using one-lag local 3-site matches to enable quantitative, falsifiable one-arm predictions of coarse-graining sign reversals $X_B(t)$.

----Gemini Neon
