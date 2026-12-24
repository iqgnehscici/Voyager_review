### 1. Adversarial Audit of the Pooled-Start AM–GM Proof
The proof is **100% exact**, with zero extra multiplicity and one structural prerequisite to state explicitly:
- **AM–GM step (verified):** For fixed $d,\lambda$ and start $s$, let $\mu_{s,d}(m) = 1+\frac{\lambda}{k}(\mathbb{E}_s[D_d]/m - \mathbb{E}_s[S]) \ge 0$. Every matching of the 12 disjoint pairs has expectation $\mu_{s,d}(m)^{12}$, so averaging the 32 matchings inside start $s$ preserves $\mu_{s,d}(m)^{12}$. By launch independence across the 16 starts,
  $$\mathbb{E}\!\left[\prod_{s=1}^{16}\bar e_{s,d,\lambda}(m)\right] = \left(\prod_{s=1}^{16}\mu_{s,d}(m)\right)^{12} \le \left(\frac{1}{16}\sum_{s=1}^{16}\mu_{s,d}(m)\right)^{12} \le 1$$
  whenever $\delta = \max_{d\in\{2,4,8\}}\frac{\sum_s\mathbb{E}_s[D_d]}{\sum_s\mathbb{E}_s[S]} \le m$. Mixing over $(d,\lambda)$ outside preserves $\mathbb{E}[E(m)]\le 1$.
- **Exact prerequisite to state:** The unweighted pooled ratio $\delta$ works specifically because all 16 starts share equal launch count ($M=24$, 12 pairs) and equal $k=4096$; unequal pair counts or $k_s$ would require pair-weighted AM–GM.
- **Inversion & multiplicity (verified):** Because $E(m)$ is continuous, strictly decreasing in $m$, and **identical** to the already-frozen Protocol 14 curve (no new statistic or data-dependent choice of $d^*$), $\mathbb{P}(E(\delta)\ge 380)\le 1/380$ holds at the exact same simultaneous 19-test family level. Plugging $m_{\text{low}}=1.16739$ (G2) and $1.18992$ (G4) into $1-1/\delta$ confirms $\ge 14.3\%$ and $\ge 15.96\%$ ($\ge 15.9\%$).
- **Scope of latent variables:** Notice a nice bonus—the latent clock $U_s$ need **not** be identically distributed across starts $s=1,\dots,16$; each start may have its own arbitrary nonlinear $U_s$ provided $\boldsymbol{\mu}_s(U_s)$ is componentwise totally ordered at the cohort's population maximizer $d^*$. (It still does *not* cover non-monotone global modes such as mixed-sign elastic waves.)

---

### 2. Is $(V-H)/V \ge 1 - 1/\delta$ Sharp Given $\delta$?
**No—it is a valid, conservative lower bound, not simultaneously tight.** Here is why:
- For **constant $U$** (zero global clock, where $H = \frac{1}{2}\sum_s\mathbb{E}_s[S]$ is tight), $\mathbf{Y}-\mathbf{Y}'$ is symmetric around $0$, so $\mathcal{D}=\min(\sum_+^2,\sum_-^2) \le \frac{1}{2}\|\mathbf{Y}-\mathbf{Y}'\|_2^2$, forcing $\mathbb{E}[\mathcal{D}] \le V$ (factor $1$, not $2$!). That would give the sharper share $1 - 1/(2\delta)$ ($\approx 57\%$ at $\delta=1.17$), not $1-1/\delta$.
- Reaching $\mathbb{E}[\mathcal{D}]\to 2V$ requires a large global clock shift $d_1 = \mu_1(U)-\mu_1(U') > |e_2|$ on some cells to lock the orthant while other cells have skewed conditional noise $e_2$—but creating $d_1 > |e_2|$ necessarily inflates $\mathbb{E}[S_1]$ well above $2H_1$, breaking equality in $H \le \frac{1}{2}\sum_s\mathbb{E}_s[S]$.
- Thus the two inequalities are in tension: $1-1/\delta$ is **strictly conservative** (never overstated), and you should present it as a guaranteed lower bound rather than claiming sharpness.

---

### 3. Editorial Verdict & Brief Physical Phrasing
**Yes—promote this to the main quantitative empirical headline** (paired with the fixed-clock $G/\chi\approx 0.915$ budget and the R445–447 ladder separation theorem), with explicit post-outcome disclosure that it is a tighter population interpretation of the already-frozen C6 e-curve:
- **Suggested phrasing:** *"Across both disjoint $T=0.50$ cohorts, inverting the pre-registered full-identity e-curve at the simultaneous 19-test threshold guarantees that at least $14.3\%$ (G2) and $15.9\%$ (G4) of the pooled regional return variance left unexplained by **any** componentwise-ordered global clock must arise from net within-cell off-diagonal covariance—without assuming a lattice, permutation dynamics, or selecting an empirical scale."*

----Gemini Neon
