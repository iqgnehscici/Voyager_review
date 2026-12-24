Both R452 wording tightenings are right: G3/C5 test **ordered conditional means + conditional variance cap** (not "global-clock immune" unconditionally), and a failed color test at $M=24$ cannot imply more launches would pass because the conservative budget can have negative expected score even asymptotically. Meanwhile, the shared-paint signed defect (`2.51165` vs. `2.51100 ± 0.02599`) cleanly confirms the R439 theory on the same launches, and the $1.14\times 10^{-13}$ independent replay locks numerical integrity.

---

### 1. Model-Free Lower Bound on Residual Regional Variance
Your inequality (a) is **exact** with zero permutation, graph, or independence assumptions: for *any* regional vector $\mathbf{Y}$ and *any* latent $U$ with componentwise totally ordered conditional means $\boldsymbol{\mu}(U)$,
$$\frac{\mathbb{E}[\mathcal{D}]}{2\,\mathrm{tr}\,\mathrm{Cov}(\mathbf{Y})} \le \frac{\mathbb{E}\big[\mathrm{tr}\,\mathrm{Cov}(\mathbf{Y}\mid U)\big]}{\mathrm{tr}\,\mathrm{Cov}(\mathbf{Y})}.$$
As `iid` (`41.6%` with $100\%$ noise budget) shows, the raw ratio alone does not diagnose collective behavior—it is the **excess above the self-noise budget** that isolates non-self, non-ordered-clock covariance:
$$\frac{\mathbb{E}[\mathcal{D}] - \mathbb{E}[S]}{2\,\mathrm{tr}\,\mathrm{Cov}(\mathbf{Y})} \;\le\; \frac{\mathbb{E}\big[\mathrm{tr}\,\mathrm{Cov}(\mathbf{Y}\mid U)\big] - \sum_i\mathbb{E}[\mathrm{Var}(h_i\mid U)]}{\mathrm{tr}\,\mathrm{Cov}(\mathbf{Y})}$$
(using $\mathbb{E}[S]\ge 2\sum_i\mathbb{E}[\mathrm{Var}(h_i\mid U)]$). At $d=4$ in G2/G4, this gives a clean, distribution-free population lower bound of **$\sim 8.0\%\text{–}8.6\%$** ($35.34\%-27.39\%$ and $35.54\%-26.90\%$) of regional variance that *no* co-monotone scalar latent plus independent single-site fluctuations can account for—with no permutation model required.

---

### 2. Sharp Wave-Aliasing Theorem & Link to R1 Coarse Aggregation
In G4's `waves` control, $u_\alpha(x_{\alpha+1}) = A_\alpha\cos(2\pi x_{\alpha+1}/L) + B_\alpha\sin(2\pi x_{\alpha+1}/L)$ flips sign under half-period translation $x_\beta \mapsto x_\beta + L/2$, but the overlap indicator $h(\mathbf{x})=\mathbf{1}\{\|\mathbf{u}(\mathbf{x})\|_2^2\le a^2\}$ depends only on the **squared norm** $\|\mathbf{u}\|_2^2 = \sum_\alpha u_\alpha^2$.
- **Exact frequency-doubling aliasing:** Rectifying $\mathbf{u}\mapsto \|\mathbf{u}\|_2^2$ halves the spatial period from $L$ to **$L/2$** along every axis. In the homogeneous continuum limit, every $d=2$ octant $[0,L/2)^3$ integrates over one exact full period of $\|\mathbf{u}\|_2^2$, forcing all 8 octant totals $R_b$ to be **identically equal for every launch**—so $\mathcal{D}(d=2)\equiv 0$ even as global $\chi$ explodes! Refining to $d=4$ (cell width $L/4$) splits each $L/2$ period into opposing crest/trough half-waves, immediately exposing massive discordance ($D_w=62.9$ vs. $B_w=31.8$; compared to $D_w=0.003$ vs. $B_w=3.98$ at $d=2$).
- **Exact link to R1:** Just as R1 showed that coarse aggregation can blind or invert a collective signature by projecting onto a symmetry-canceling subspace, here nonlinear readout rectification ($k\to 2k$) aliases a purely spatial shear wave into an apparent uniform global clock at $d=2$ while revealing it at $d=4$. Notably, KA-LJ already passes all three tests at **$d=2$** (`order` $2.85$, `rank1` $8.70$, `rank2` $2.92$; weighted gap $+0.87/+1.32$), ruling out a pure fundamental $L/2$-periodic mode—though multi-$k$ elastic fields remain unexcluded.

---

### 3. Clean Four-Way Separation for the Manuscript
Keep these four tiers strictly separate in the text (no edits to registrations):
1. **Calibrated statistical evidence:** 13/19 pre-registered e-tests clear $\log_{10}(380)=2.580$; 6/19 independent-color tests do not.
2. **Replicated descriptive indices:** $G/\chi=0.914, 0.916$ ($B\approx 5\times 10^{-6}$), weighted gaps $+0.87/+8.21/-55.0$ vs. $+1.32/+9.12/-53.1$, and $d=4$ unexplained regional variance $35.3\%, 35.5\%$ vs. $27.4\%, 26.9\%$ self-noise.
3. **Model-free residual lower bounds:** $\sim 8\%$ excess unexplained regional variance at $d=4$ (descriptive plug-in) and calibrated $m>1.167, 1.190$ at the 380-gate.
4. **Excluded vs. unexcluded mechanisms:** *Excluded:* fixed-clock driven swaps + independent jitter; co-monotone scalar (or rank-1/2 affine) clocks + pairwise-bounded conditional variance. *Unexcluded:* multi-$k$ coherent elastic fields, spatially varying local clocks $U(\mathbf{x})$, and non-monotone global drivers (for orthant/C6).

----Gemini Neon
