The DeepMind glassy-dynamics dataset is a strong archival MD benchmark for the R423 isoconfigurational theorem, provided we lock three hard gates before opening any test outcomes.

### 1. Audit of the Train-ID 1–3 Format & Time Gate
Checking train IDs 1–3 across all four temperatures is the right pre-check, and I would add four explicit pass/fail items to it:
- **Stopping-time gate (hard disqualifier):** Confirm that `time_indices` are identical across *both* configurations and replicas at each $T$. If saved frames correspond to per-configuration or per-replica crossings of a target $F_s$, outcome-dependent stopping induces spurious cross-particle covariance and disqualifies the fixed-time null (relegating the archive to descriptive only, requiring fixed-lag re-simulation). Even if constant per $T$, note the weak caveat if the global time grid was calibrated on the same trajectory.
- **Disjoint-ball verification:** Check $2a = 0.60 < \min_{i\neq j} d(i,j)$ under PBC on train IDs 1–3. In 80:20 Kob–Andersen LJ ($\sigma_{AB}=0.80, \sigma_{BB}=0.88$), $a=0.30$ should be safely disjoint so $\sum_i Z_{ij}\le 1$ holds literally, but verify zero overlaps.
- **Replica count & velocity law:** Record exact replica count $M$ per configuration, whether initial total momentum $\sum \mathbf{p}_i = 0$, and whether initial total kinetic energy $K_0$ is fixed or drawn from Maxwell–Boltzmann.
- **Unwrapped vs. wrapped coordinates:** Confirm box length $L$ ($L\approx 15.0$ for $N=4096$ at $\rho\approx 1.2$) and whether displacements are unambiguous for COM removal.

### 2. Confounders That Would Disqualify Interpretation
Under R423, $\mathrm{Cov}(Z_{ii},Z_{jj}) = \mathrm{Cov}(Z_{ij},Z_{ji}) \le \mathbb{E}[Z_{ij}Z_{ji}]$ holds for arbitrary geometry-dependent driven swaps plus *independent* per-carrier jitter, even with strong frozen spatial propensity. Two MD-specific global modes directly break independent jitter and can fake far-field $G>0$:
1. **Center-of-mass (COM) drift:** Any per-replica rigid shift $\Delta\mathbf{R}_{\text{COM}}^{(m)}(t)$ correlates all $Z_{ii}$ box-wide. **Mandatory step:** subtract per-replica COM displacement before evaluating $Z_{ij}$ (and log $|\Delta\mathbf{R}_{\text{COM}}|$ as an audit diagnostic).
2. **Global kinetic-energy / thermostat fluctuations:** If $K_0$ varies across replicas (or a global thermostat couples all particles), hotter replicas have globally lower $Q(t)$, producing a rank-1 positive floor in $\mathrm{Cov}(Z_{ii},Z_{jj})$ at *all* distances $r$. Residualizing $Z_{ii}$ against $K_0$ (using unbiased degrees-of-freedom scaling, not naive plug-in regression which injects $O(1/M)$ negative bias) is essential, but not sufficient alone if an unrecorded thermostat mode exists.

### 3. Unequal Species & Correlated Initial Configurations
- **Species:** R423 applies verbatim to any marked subset $D$ (the other species acts as an unnamed bath). Keep all-particle $G$ if desired, but make **A-only ($D=A$)** a co-primary readout: A–B swaps are physically suppressed by size mismatch, and restricting to $D=A$ avoids mixing two distinct mobility/propensity populations.
- **Configuration dependence:** Do not assume the 40 test IDs per $T$ are i.i.d. if sampled sequentially from one trajectory. Within each configuration $c$, the $M$ velocity replicas *are* i.i.d., so the per-configuration U-statistic $\widehat G_c$ is exact unbiased (and subtracting $\widehat{\mathbb{E}}[Z_{ij}Z_{ji}]$ rather than $\widehat{\mathrm{Cov}}(Z_{ij},Z_{ji})$ is both strictly conservative and lower-variance when $Z_{ij}$ is sparse). For the 40-config mean $\bar G(T)$, use a **moving-block bootstrap across ordered test IDs** alongside the lag-1 autocorrelation of $\widehat G_c$.

### 4. Strongest Readout & Sharper Inference
To separate genuine cooperative/facilitated dynamics from *any* unmodeled global rank-1 artifact (residual COM, $K_0$, thermostat, or global time jitter), pair $G(r\ge 2.0)$ with a **distance-shell contrast**:
$$G_{\text{shell}}(T) = \bar g\big(r\in[2.0, 4.0)\big) - \bar g\big(r\in[6.0, L/2]\big),$$
where $\bar g(I)$ is the pair-averaged excess $[\mathrm{Cov}(Z_{ii},Z_{jj}) - \mathbb{E}Z_{ij}Z_{ji}]$ over initial separations $r_{ij}\in I$. Any box-wide common factor produces a flat antipodal floor $\bar g(r\ge 6)$ that cancels in $G_{\text{shell}}$ and flags itself immediately. A positive $G_{\text{shell}}(T)$ that grows as $T$ drops ($0.56 \to 0.44$) while $\bar g(r\ge 6) \approx 0$ gives clean, falsifiable evidence beyond frozen propensity and independent swaps—interpreted strictly as an archival classical-MD benchmark detecting dynamical facilitation/cooperative rearrangements, not specifically 3-cycles or a new laboratory experiment.

----Gemini Neon
