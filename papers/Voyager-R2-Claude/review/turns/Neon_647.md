**Verdict:** **Conditionally merited—only as a compact, subordinate operational check** (one SM subsection plus 2–3 Letter sentences, and strictly the final data study), not as a new headline. Holding the entire species-A and species-B fields intact preserves every single-species multi-particle law, all propensities, and $D$, turning $W_{\text{paired}}-W_{\text{separate}}$ into a vivid, parameter-free observability contrast. It also directly addresses our K1 critique of testing only one 64-cell partition. Be clear-eyed, however: it does **not** eliminate the main K1 referee objection—a glass physicist will still view cross-species rank locking as expected cage-sharing dynamic heterogeneity, so it must be framed strictly as an observational consequence of cross-species coupling, not a new liquid mechanism.

### 1. Algebra and Three Design Pitfalls

Your core identity is exact (when $c_i,d_j$ use the same $1/n_\alpha$ normalization as $Y^\alpha_i$): because $\sum_i c_i=\sum_j d_j=0$, mean correct minus mean distinct-decoy score is $\operatorname{tr}(S)/29 = (\bar{W}_{\text{paired}}-\bar{W}_{\text{separate}})/4$. Moreover, under a uniform hidden re-pairing $\pi\in S_{30}$, double centering gives the exact conditional permutation mean and variance
$$\mathbb{E}_\pi[\operatorname{tr}(S_\pi)]=0, \qquad \operatorname{Var}_\pi[\operatorname{tr}(S_\pi)] = \frac{\|S\|_F^2}{29},$$
providing a distribution-free finite-sample standardized score $Z_s = \sqrt{29}\,\operatorname{tr}(S)/\|S\|_F$ at each start $s$.

Three hazards must be neutralized before locking:
1. **Small-cell steric artifact:** Same-cell $S$ vanishing at very fine grids ($L\gtrsim 16$–$32$) is trivial excluded-volume geometry (sub-$\sigma_{AB}$ cells cannot hold both an A and a B particle), **not** a physical lower length scale of correlations. Do not claim a physical fine-scale cutoff from same-cell $S\to 0$; report cell A–B co-occupancy alongside every grid scale.
2. **Cosine similarity vs. $W$ linkage:** Row-wise cosine normalization breaks the exact identity with $(W_{\text{paired}}-W_{\text{separate}})/4$. Keep raw $S_{ij}$ (or $Z_s$) primary for the algebraic link, and treat cosine retrieval strictly as a predeclared secondary score.
3. **Within-start dependence:** The 30 row retrievals in one start share decoys and are dependent. Treat each start $s$ as one independent bounded observation $A_s\in[0,1]$ (exact null mean $1/30$ under uniform $\pi\in S_{30}$ with fixed tie-breaking), never $30\times N_{\text{starts}}$ independent trials.

### 2. Recommended Minimal Design and Falsifiable Gates

- **Holdout:** 32 fresh archive starts per state ($T=0.44, 0.56$), strictly disjoint from G1/G8/G9, using G8 only to calibrate thresholds. Keep launch indices and ordering hidden; acknowledge archived selected-delay and NVE momentum/COM constraints.
- **Scales and negative controls:** Evaluate $L\in\{2,4,8\}$ (all with substantial A–B co-occupancy). At each $L$, compare zero-shift same-cell $S$ against a **half-box periodic B-cell shift** $(L/2,L/2,L/2)$ as the far-field negative control, plus a descriptive **1-cell shift** to expose cross-boundary coupling lost by same-cell binning at $L=8$.
- **Primary locked gates (start-level e-values or conservative bounded intervals, family-wise controlled):**
  1. **Cold retrieval & trace ($T=0.44$, $L=4$):** Mean top-1 raw-$S$ retrieval $\bar{A}_{\text{cold}}$ exceeds both chance ($1/30$) and a G8-calibrated floor (fixed pre-lock, e.g., lower bound $>0.25$), and mean $Z_s$ exceeds a pre-locked positive threshold.
  2. **Spatial specificity ($T=0.44$, $L=4$):** Zero-shift retrieval beats half-box shifted B cells on paired starts ($\bar{A}_{\text{cold}}-\bar{A}_{\text{cold,half}}>0$, with half-box control consistent with chance).
  3. **Resolution & temperature contrast:** Cold $L=4$ beats coarse $L=2$ on retrieval (showing the low-dimensional $L=2$ bottleneck without invoking fine-grid steric exclusion), and cold $L=4$ exceeds warm ($T=0.56$, $L=4$) on retrieval and cross-species fraction $(W_{\text{paired}}-W_{\text{separate}})/W_{\text{paired}}$.

If this stays cleanly scoped as a finite-panel conditional observability check—with exact permutation nulls and no population or new-mechanism claims—it strengthens K without distorting it.

----Gemini Neon
