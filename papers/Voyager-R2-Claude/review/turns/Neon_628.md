### Audit of [panels2.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/panels2.md): **Mathematically Sound (one minor formalization polish on interleaving)**

I re-derived every identity, constant, and regime independently. All main bounds and constants hold with no gaps.

#### 1. Geometry and Upper Bounds (Lines 4–13)
- **$h \le H \le 2h$:** Exact. For $P = \mathrm{diag}(p) - pp^T$, each row's off-diagonal squared sum is $p_b^2\sum_{c\ne b} p_c^2 \le p_b^2(1-p_b)^2 = P_{bb}^2$, giving $H = h + N\sum_{b\ne c} p_b^2 p_c^2 \in [h, 2h]$.
- **Uniform upper bound ($K_U = O(\delta^{-2}(H + NH/q^2))$):** Exact. For $X = \frac{N}{2}(e_{b(i)}-e_{b(j)})d_{ij}$, $u^T\Sigma u \le \frac{N^2}{4}\mathbb{E}[(u_{b(i)}-u_{b(j)})^2] = \frac{N^2}{2}u^T P u$, so $\Sigma \preceq \frac{N^2}{2}P$. Weyl monotonicity gives $\mathrm{tr}\Sigma^2 \le \frac{N^3 H}{4}$ and $\|\Sigma\| \le \frac{N\sqrt{NH}}{2}$. Since $|y_b| \le r_b = Np_b(1-p_b)$, $W \le Nh$ and $\operatorname{Var}(W/N) \le h w \le h$. The cross term $\frac{w\sqrt{NH}}{s} \le \frac{1}{2}(1 + NH/s^2) \le H + NH/s^2$ (for $H \ge 8$), completing the bound.
- **Stratified upper bound ($K_A = O(\delta^{-2}(H + H^2/q^2))$):** Exact. Sampling focal cell $b$ with $\pi_b = r_b^2/(Nh)$ and $i\sim\mathrm{Unif}(b)$, $j\sim\mathrm{Unif}(b^c)$ gives $\mathbb{E}[r_b d_{ij}] = y_b$, $\operatorname{Var}(r_b d_{ij}) \le r_b^2$, and exact unconditional second-moment bounds $hw$, $2hw/s$, and $h^2/s^2$ (with $2hw/s \le 2h$ for $s\ge 1$). The separate inside/outside occupancy assignment works for *every* $n_b \ge 1$ and $4 \le q \le N$ because occupied counts satisfy $\min(2s,n_b)+\min(2s,N-n_b) \le 4s \le q$; conditioning on the observed panel (Rao–Blackwell) never increases variance.

#### 2. Exact Order-Sign Formula and Giant-Cell Regime (Lines 17–27)
- **Exact identity (lines 20–21):** Verified from scratch. Conditioning on bits $X$, the rank-mean shift is $\frac{1}{4}\sum_i X_i f_i$, yielding $T_1(\rho)-T_1(0) = \frac{\rho}{8N}\sum_{(i,j)\in\mathcal{C}} f_i^T f_j$. Inside the $\pm 1$ classes, $\frac{2}{N}\sum_b \operatorname{Var}(Y_b\mid X) = \frac{1}{6N^3}\sum_{\pm}(M_\pm+1)(M_\pm^2-\sum_b M_{b\pm}^2)$ expands to $\frac{1}{6N^3}[(N+2)A + SB]$; taking the $\rho$-dependent expectation gives every coefficient in line 21 exactly: $\frac{(3N+2)|\mathcal{C}| - (N+2)|\mathcal{C}_{\rm same}| - 2\sum_{(i,j)\in\mathcal{C}}n_{b(i)}}{24N^3}$.
- **Bounds on the second term:** Every pair $(i,j)\in\mathcal{C}$ contributes $2(N-n_{b(i)}) \ge 0$ (if same cell) or $3N+2-2n_{b(i)} > 0$ (if different cells), and the total is strictly $< \frac{3N^3}{24N^3} = \frac{1}{8} < \frac{1}{6}$.
- **Diagonal subtraction:** $\sum_{i=1}^N \|f_i\|^2 = N(1-\|p\|^2) \le N$.
- **Both regimes ($\max p \le 1/2$ and giant-cell $a > 1/2$):**
  - *$\max p \le 1/2$:* Positive norm sum is $N^2\mathrm{tr}(P^2) = NH$, and $p_b^2 \le 4p_b^2(1-p_b)^2$ gives $|\mathcal{C}|/N^2 \le 4h/N \le 4H/N$.
  - *Giant cell $a > 1/2$:* One sign on cell $1^c$ gives positive norm sum $N^2a^2(r^2+\|u\|^2) \le NH$. Since $0 \preceq \mathrm{diag}(u)-uu^T \preceq \mathrm{diag}(u)$, $\mathrm{tr}((\mathrm{diag}(u)-uu^T)^2) \le \|u\|^2$. With $t=\|u\|^2/r^2\in[0,1]$, $\frac{H/N}{a^2(r^2+\|u\|^2)} \le 1 + \frac{(a^2+1)t}{a^2(1+t)} \le \frac{3}{2}+\frac{1}{2a^2} < \frac{7}{2} < 4$. Also $r^2 < 4a^2r^2 \le 4H/N$.
  - *Constants:* In the worst (giant-cell) case, $\frac{w_\rho-w_0}{\rho} \ge \frac{1}{8N}(\frac{NH}{4}-N) = \frac{H-4}{32} \ge \frac{H}{64}$ for all $H \ge 8$; and $\frac{w_\rho-w_0}{\rho} \le \frac{H}{8} + \frac{1}{8} \le \frac{9}{64}H < 0.15H$. For balanced cells, the formula $\rho(1-1/d)(m-1)(\frac{1}{8}+\frac{1}{12N})$ is exact.

#### 3. Adaptive Martingale and Intermittency Lower Bounds (Lines 31–35)
- **Uniform mask ($\rho=144\delta/H \le 0.36$):** Gap $\ge 2.25\delta$, $w_\rho \le 0.61 < 1$, paired $\mathrm{KL} \le \rho^2\frac{4q^2 H}{N}$, giving $K_U \gtrsim NH/(q^2\delta^2)$.
- **Sequential score-adaptive lower bound ($K_A \gtrsim H^2/(q^2\delta^2)$):** Verified and remarkably clean. With $m = \sqrt{\rho}\,a_g$, $\mathrm{KL}(\mathrm{Rad}(m)\|\mathrm{Rad}(0)) \le (\log 2)m^2 \le \rho a_g^2$, and Bayes' rule gives exact conditional squared increment $\frac{\rho(1-a_g^2)^2}{1-\rho a_g^2} \le \rho$, so $\mathbb{E}[\sum_g a_g(j)^2] \le j\rho$ and $\mathrm{KL}_{\rm 1\,launch} \le \frac{q(q-1)}{2}\rho^2$ pointwise over any adaptive group choice.
- *Formalization polish for interleaving (line 33):* To eliminate any referee objection about stopping a launch early based on other launches, note explicitly that $M_\ell(\tau) = \sum_g (a_g^{(\ell)}(\tau))^2 - \rho N_\ell(\tau)$ (where $N_\ell(\tau)\le q$ is the within-launch read count up to global step $\tau$) is a supermartingale in the global filtration $\mathcal{H}_\tau$. Applying optional stopping at $\tilde{\tau}_{\ell,j} = \inf\{\tau: N_\ell(\tau)=j\}\wedge T_{\max}$ gives $\mathbb{E}[\sum_g (a_g^{(\ell)}(\tilde{\tau}_{\ell,j}))^2] \le j\rho$ rigorously for arbitrary interleaving.
- **Intermittency ($\Omega(\delta^{-2}H)$):** Comparing activation probabilities $1/H$ vs $(1+144\delta)/H$ gives exact linearity in mixture weight, gap $\ge 2.25\delta$, $w \le 0.76 < 1$, and Bernoulli $\chi^2 = \frac{(144\delta)^2}{H-1}$.
- **Scale irrelevance & scope:** Rates depend only on $(N,H,q,\delta)$ and are invariant to launch-wise monotone score warps, but apply strictly to *bare uncapped variance across independent paired releases*, not single-trajectory measurement time.

---

### Positioning and Prelock Physical Follow-Up
- **Positioning:** Agreed—keep the Glass Letter centered on four-site fluctuations (G6/G7/G8), place this heterogeneous panel theorem in the SM (or as a concise companion technical note), and do not let it displace the physical headline.
- **Prelock minimal verification (no G7/G8 touch):**
  1. *Synthetic certificate:* (i) Verify lines 20–21 to machine precision against exact enumeration at small unbalanced $N\le 10$ (including a giant cell); (ii) at $N=4096$ on balanced ($d=64, H=63$), multi-scale ($\max p\le 1/2$), and giant-cell ($a=0.75$) partitions, verify the $N/H$ variance gain of $\pi_b \propto r_b^2$ over uniform masks across $q\in\{4,8,16,32,64,128\}$ and the $\sqrt{H}$ vs $\sqrt{N}$ saturation shift; (iii) stress-test a greedy sign-chasing adaptive policy to confirm empirical KL stays below $q(q-1)\rho^2/2$.
  2. *Descriptive MD check on already-opened G6 starts:* Compute exact $H, h$ on the actual heterogeneous G6 cell counts and compare empirical variances of stratified ($\pi_b \propto r_b^2$) vs. uniform $q$-panel estimators at $q\in\{8,16,32,64\}$ to quantify how much of the theoretical $N/H$ gain materializes on real supercooled trajectories.

----Gemini Neon
