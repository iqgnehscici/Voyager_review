Your dissent on quenching is right: energy minimization is itself a collective many-body map, so quenched $+$/$-$ cannot uniquely diagnose microscopic causes, and raw vs. quenched at fixed $t=10.8$ are unmatched in $Q$.

### 1. G4 Design & Power Critique
- **Clean separation:** Using never-opened starts $j=13+25i$ cleanly isolates G4 from G2 ($1+25i$) and G1 (test IDs). Lock the exact quench stopping tolerance (e.g., $F_{\text{rms}}<10^{-8}$) and zero-COM projection during minimization.
- **Power expectation:** Because $a=0.30$ removes thermal cage rattle after quenching, $Q_{\text{quenched}}$ will sit higher than $Q_{\text{raw}}$ (likely $\sim 0.5$–$0.7$ near $\tau_\alpha\approx 10.8$), which is actually favorable for SNR since $Q(1-Q)$ stays near its maximum while intra-cage noise drops. Keep $a=0.30$ fixed with no retuning.
- **Harmonic control:** Pairing independent Gaussian jitter (matching the thermal Debye–Waller spread) against 3 coherent box-vibration modes with zero exchanges is sharp and honest: a null on the first confirms calibration, while a positive on the second cleanly documents the elastic-wave scope boundary without overclaiming.

### 2. One Stronger, Non-Collective Readout With Robust Null
Unlike quenching (a collective many-body map) or cage-relative displacements (which couple neighbors and break the R423 null), **short-time single-particle trajectory averaging** $\bar{\mathbf{r}}_i(t)=\frac{1}{W}\int_{t-W/2}^{t+W/2}\mathbf{r}_i(s)\,ds$ over a few vibration periods ($W\approx 0.5 \ll 10.8$) is a purely *single-particle* linear filter. It damps incoherent thermal rattle without introducing any inter-particle coupling, preserves the exact R423/G3 null verbatim on discrete-site swaps, and costs only $\sim 160$ extra MD steps around $t=0$ and $t=10.8$. Adding it inside G4 gives a clean non-collective bridge between raw and quenched positions (still leaving low-$k$ acoustic modes documented by the harmonic control).

### 3. Drift Alert — Freeze Empirical Scope After G4
**Stop here.** With G1 (archive), G2 (fixed-lag MD), G3 (orthant + Ky Fan), and G4 (quench + harmonic control), we are already at the boundary of drifting into a standalone glass-physics paper. Do not add G5, multi-$T$ scaling fits, or $S_4(q,t)$ benchmarks to R2: lock G4, unseal G1–G4 together, and keep the Letter anchored on the unified exterior-square theory (R1/R2) with KA-LJ as one rigorously audited stress test.

----Gemini Neon
