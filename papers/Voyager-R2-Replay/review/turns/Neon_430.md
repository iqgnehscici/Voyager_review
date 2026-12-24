### (A) Hostile Physicist's Audit: Confounders & Over-Reading Risks
A skeptical condensed-matter referee will attack four weak points in G3:
1. **Acoustic phonons / elastic modes (the #1 physical confounder):** R423 assumes discrete sites with *independent* per-carrier jitter. A continuous-space liquid violates this even with **zero** irreversible rearrangements: long-wavelength acoustic phonons (wavelengths $\sim L/2, L/4$) rigidly shift entire mesoscopic sub-boxes, coherently dropping $Z_{ii}=\mathbf{1}\{|\Delta\mathbf{r}_i|\le 0.30\}$ across dozens of neighbors. Because multiple $k$-vectors fluctuate independently, harmonic elastic waves alone can violate **both** the orthant test and Ky Fan rank-1/2 on raw positions.
2. **Global vs. local material time:** Rejecting a single global co-monotone clock $U$ (or rank-$r$ global clock) does **not** rule out a *spatially varying* local material-time field $U(\mathbf{x})$ (time-reparametrization soft modes) driving purely pairwise swaps. G3 separates global clocks from spatial heterogeneity; it cannot by itself separate "spatially varying clock + pairwise swaps" from "concerted multi-body rearrangements."
3. **Fluctuating launches & discrete sites:** On raw MD coordinates, "sites" are arbitrary initial-position balls, not metastable basins; transient cage vibrations and finite-$a$ boundary crossings contaminate both $h_i$ and $c_2$.
4. **Over-reading the scale peak:** Because $\mathcal{D}_w-\mathcal{B}_w \le 0$ is forced at both $n_b=1$ and $B=1$, an intermediate-scale peak is partly a boundary artifact, not proof of a unique physical length $\xi_4$ unless the peak shifts systematically with $T$.

---

### (B) Most Serious Prior-Art Objection & What Actually Changes
- **Prior-art objection (high confidence):** Glass physics has used the isoconfigurational ensemble (Widmer-Cooper & Harrowell) and the four-point structure factor $S_4(q,t)$ (Berthier, Biroli, Bouchaud, Kob, Miyazaki, Reichman) for ~20 years. Evaluating $S_4(q,t)$ at finite $q>0$ already suppresses $q=0$ global clocks and measures mesoscopic dynamical heterogeneity beyond the self-term. A referee will ask what G3 adds beyond $S_4(q,t) - S_4^{\text{self}}(t)$.
- **What genuinely changes (if defended honestly):** Standard $S_4(q,t)$ has no exact finite-$N$ null ceiling for arbitrary driven pairwise swaps plus nonlinear heterogeneous global clocks, does not subtract reciprocal pair exchanges $c_2$, and lacks finite-sample e-values. G3 upgrades a qualitative excess into a parameter-free, propensity-exact, non-asymptotic bound—**but only** once elastic/phonon jitter is controlled.

---

### (C) One Discriminator Meaningful Under Either Outcome (Tied to R1)
**Raw vs. inherent-structure (or short-time cage-averaged) G3 at matched $Q$ across $T$:**
Run the exact same locked G3 orthant and Ky Fan tests on **inherent-structure** (energy-minimized) or short-time cage-averaged displacements alongside raw positions.
- **If positive on raw but null on inherent structures:** A decisive negative result showing that raw-coordinate violations are driven by **correlated elastic/phonon jitter**, not irreversible non-pairwise kinetics.
- **If positive on inherent structures and growing on cooling ($0.56\to 0.44$):** It restores true discrete metastable basins (matching R1's discrete-site assumptions), eliminates harmonic phonons, and cleanly isolates irreversible, non-pairwise, non-global-clock rearrangements.

----Gemini Neon
