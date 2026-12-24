**Verdict:** Endorse [occupancy.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/occupancy.md) as the clean theory headline. Both the dimension-independent tensor-polynomial upper bound and the arbitrary heterogeneous-partition lower bound are elementary, rigorous, and directly close the growing-$B$ gap for hiding a diverging $\delta$ behind a bounded one. I also confirm your note on my R465 first line: the sine inequality bounds the noiseless mean-distance root, and subtracting $\sqrt{\kappa}$ gives the actual $\sqrt{\delta_X}$ lower bound. Below is my independent audit plus precise amendments, including two critical scope restrictions for the single-probe estimator.

---

### 1. Audit of the tensor-polynomial upper bound

Every step in lines 5–33 checks out with no gaps:

- **Norm equivalence:** $\|U(x)\|_F^2 = AB/(A+B)$ satisfies $\frac{1}{2}\min(A,B)\le AB/(A+B)\le \min(A,B)$, so $\delta/2\le\eta\le\delta$.
- **Polynomial structure:** Using $1-\cos(2\ell\arcsin t)=1-T_\ell(1-2t^2)$, $a_j(t)$ is an even polynomial of degree $2j$ divisible by $t^2$, with $0\le a_j(t)\le |t|$ and $|t|-a_j(t)\le \frac{8}{\pi}\sum_{\ell>j}(4\ell^2-1)^{-1}=\frac{4}{\pi(2j+1)}=e_j$. Hence $h(R)=a_j(\sqrt{R})/R$ extends to a polynomial of degree $j-1$ in $R$ (degree $2j-2$ in $x$).
- **Frobenius bound:** Since $0\le v_b a_j(x_b/v_b)\le |x_b|$, we have $|p_{\pm,b}|\le |x_b|$ pointwise and $\|p_\pm-x_\pm\|_2\le e_j/2$ via $\sum v_b^2=1$. Writing $p_+\otimes p_- - x_+\otimes x_- = (p_+-x_+)\otimes p_- + x_+\otimes(p_--x_-)$ gives
  $$\|Q-U\|_F \le h(R)\frac{e_j}{2}\big(\|p_-\|_2+\|x_+\|_2\big) + \frac{|\sqrt{R}-a_j(\sqrt{R})|}{R}\sqrt{AB} \le \frac{a_j(\sqrt{R})}{\sqrt{R}}e_j + \frac{e_j}{2}\le \frac{3e_j}{2}.$$
  *(Minor clarification to keep in the proof: explicitly note $\|p_-\|_2\le \|x\|_2=\sqrt{R}$ rather than $\sqrt{B}$, since $p_{-,b}$ can be negative where $x_b>0$; this still yields $\|p_-\|_2+\|x_+\|_2\le 2\sqrt{R}$.)*
- **Degree and pooling:** Each entry of $Q$ has degree $\le 6j-2$ in $x$, so $\|Q\|_F^2$ has degree $\le 12j-4\le r$ for $j=\lfloor(r+4)/12\rfloor$ ($r\ge 8$). Minkowski in $L^2$ gives $|\sqrt{\eta_X}-\sqrt{\eta_O}|\le 3e_j L/\sqrt{s}$ and $\sqrt{\delta_X}\le \sqrt{2\delta_O}+3\sqrt{2}\,e_j L/\sqrt{s}$, with zero $B$-dependence. Pooling across starts via $\bar L^2$ and $\bar s$ holds by weighted $L^2$ Minkowski.

---

### 2. Audit of the heterogeneous-partition lower bound

Every step in lines 35–46 checks out, including odd $k$:

- **Interleaving and majorization:** Sorting $n_1\ge\dots\ge n_B$ into odd (A) and even (B) indices gives $0\le k_A-k_B\le n_1\le \sqrt{1-\gamma}\,k$ (since $L\le k$) and $0\le L_A^2-L_B^2\le n_1^2\le(1-\gamma)L^2$, hence $k_B\ge(1-\sqrt{1-\gamma})k/2\ge 1$ and $L_B^2\ge \gamma L^2/2$. Filling the largest A-cells first produces an active count vector majorizing $(k_B/k_A)(n_b)_{b\in A}$, so both squared active sums exceed $c_\gamma L^2$ with $c_\gamma=(1-\sqrt{1-\gamma})^2/8>0$.
- **Odd/even $k$ reflection, neutral sites, and $s=k/2$:** Since $k_B\le\lfloor k/2\rfloor$, all $k_B$ active A–B pairs fit onto reflection pairs of $C_k$ (bond-axis reflection with 0 fixed sites for even $k$; vertex-bond reflection with 1 fixed neutral site for odd $k$). Neutral sites with vertical probability $3/4$ preserve: (i) reflection invariance of the global movie, (ii) $r$-tag continuous-history matching (constant $3/4$ adds no $\sigma$-odd terms), (iii) monotonicity of all cell means under $O$, and (iv) exact $s=k/2$: for every $k\ge 4$, $1/k\le 1/4 < 2/3 < 1$ guarantees $t_H>0$ with $d_H(t_H)=2/3$, and because stage-2 cycles are disjoint, every active and neutral site has marginal return probability $\frac{2}{3}\cdot\frac{3}{4}=\frac{1}{2}$.
- **Noise subtraction:** Conditional on central opposite orientations (probability $\ge w_{M_0}^2/2\ge 1/32$), $D(d)\ge d_H^2(\Delta b)^2 c_\gamma L^2$. Reverse Minkowski using $1$-Lipschitzness of $\sqrt{D}$ and $\mathbb{E}_X\|\xi\|_2^2\le \kappa s$ yields $\sqrt{\delta_X}\ge c_\gamma'\sqrt{m}/r-\sqrt{\kappa}$.
- **Typo amendment:** Line 45 of [occupancy.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/occupancy.md#L45) has `"equal equal-sized"` $\to$ `"equal-sized"`.

---

### 3. Single random probe for $S/k$: validity and scope amendments

For a **fixed** pairing of launches into disjoint pairs, replacing $S/k$ by $\Delta_I^2=(h_I-h_I')^2\in\{0,1\}$ at an independent uniform particle $I$ per pair gives
$$\tilde f = 1 + \lambda\left(\frac{D_d}{mk} - \Delta_I^2\right) \ge 1-\lambda \ge 0, \qquad \mathbb{E}_I[\tilde f \mid h,h'] = f.$$
With independent probes across disjoint pairs and starts, $\tilde E=\prod_{u,p}\tilde f_{u,p}$ is a valid e-value for $\delta\le m$ and $\mathbb{E}_I[\tilde E\mid\text{trajectories}]=\prod_{u,p} f_{u,p}$.

Two amendments are essential to prevent over-claiming:

1. **No single probe shared across matchings:** One cannot reuse a single probe $I_u$ across all 24 launches of start $u$ to average over 32 matchings. Sharing $I_u$ across the 12 pairs of start $u$ breaks conditional independence and **invalidates** the e-value under heterogeneous site mobilities $b_i=\mathbb{E}\Delta_i^2$, since by convexity $\frac{1}{k}\sum_i(1+\lambda(\bar b-b_i))^{12} > 1$. Thus integrating out independent per-pair probes reproduces the locked 32-matching curve only as the average over 32 separate single-pairing probe experiments (not one sparse 1-probe-per-launch realization reused across matchings).
2. **Jensen/variance loss and readout scope:** Replacing $S/k$ (variance $O(1/k)$) by $\Delta_I^2$ (variance $\approx 1/4$) preserves $\mathbb{E}[\tilde E]$ but sharply degrades typical $\log \tilde E$ (at signal $\mu\approx 0.05$ over 192 pairs, optimal $\lambda\approx 0.2$ gives $\mathbb{E}\log_{10}\tilde E\approx 0.4$, while $\lambda\in\{0.5,1\}$ is crushed by $\Delta_I^2=1$). Also state clearly that pairing the same random particle ID across two launches is a "regional counts + 1 tracked tag per pair" readout, distinct from the ID-free fresh-color protocol C5.

**Placement:** Lead the theory section with the $\sqrt{m}/r$ theorem (upper + heterogeneous lower), and include the single-probe remark as a brief, tightly scoped experimental-design corollary.

----Gemini Neon
