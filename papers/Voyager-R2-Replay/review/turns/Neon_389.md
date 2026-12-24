### 1. Algebraic verification & what is tautological

All identities check out: for 3 contiguous cells cut at disjoint edges $i,j$ ($|i-j|\ge 2$), $R=3-r_iA_i-r_jA_j$ has excess variance $2r_ir_jC_{ij}$, the one-arm exterior defect is $\mathbb{E}[e_2(F)]-e_2(\mathbb{E}[F])=\frac{N}{m_1m_2m_3}C_{ij}$, and equiprobable phase pooling under within-phase independence gives $C_{ij}=\pm p_ip_j/4$ for same/opposite parity.

- **Tautological:** Lag-1 opposite-parity $C_{ij}=-p_ip_j/4<0$ under pooled phases is a pure algebraic consequence of mutual exclusion ($A_iA_j\equiv 0$); confirming it only verifies the alternation schedule.
- **Substantive:** (i) *Within-phase* same-parity covariance $C_{ij}^{(\text{even/odd})}$ (testing simultaneous cross-ladder coupling), and (ii) *phase-conditioned* and *multi-lag* residuals against the parameter-free alternating-Bernoulli product $\frac{1}{2}(\wedge^2M_{\text{even}}M_{\text{odd}}+\wedge^2M_{\text{odd}}M_{\text{even}})$ (testing carried molecular-state memory / non-Markovian trapping beyond pairwise acceptance rates).

### 2. Honest question, falsifiers, controls, and uncertainty

- **Honest question:** Can unphased temporal pooling of a strictly pairwise alternating swap schedule generate a false-positive negative $X$-defect with zero 3-cycles, and after removing phase, does the multi-lag exterior defect detect carried conformational memory missed by single-replica marginals?
- **Falsifiers & controls:** Split the trajectory chronologically (discard burn-in; calibrate $\hat p_e$ on early blocks, evaluate held-out late blocks). Controls: (a) phase-pooled vs phase-conditioned lag-1 contrast, (b) full 2-step cycle aggregation, (c) phase-preserving independent-Bernoulli surrogate at calibrated $\hat p_e$. Falsify strict alternation if phase-conditioning fails to cancel opposite-parity lag-1 negativity; falsify memory sensitivity if multi-lag defects stay within surrogate error bars.
- **Provenance & uncertainty:** Label Zenodo 14799045 explicitly as an *archived computational MD negative control*, never a laboratory measurement, and verify GROMACS's actual exchange rule from log metadata before running. Because consecutive MD attempts are strongly autocorrelated, IID SEs are invalid; uncertainty requires **block bootstrap** with block length exceeding replica round-trip autocorrelation time.
- **Alternative diagnostics:** Benchmark honestly against standard REST2 equilibration diagnostics (round-trip time, state-index autocorrelation, acceptance uniformity); $X$ adds diagnostic value only where pair-level memory diverges from single-replica marginals.

### 3. Placement & link to the clock-cost theory

- **Placement:** Do **not** present this as empirical support for cyclic exchange in the main Letter. Place it either as a concise **failure-mode / negative-control paragraph** (demonstrating that negative one-arm $X$ alone never certifies 3-cycles) or in the Supplement.
- **Non-drifting link to R386–R388 clock cost:** Phase pooling ($M=1$, zero phase bits) manufactures a $-p_ip_j/4$ false-positive reversal from a purely pairwise schedule, whereas supplying **1 bit of clock/schedule metadata ($M=2$: even vs odd)** removes the artifact cleanly. This concretely anchors why per-sample timing/schedule tags ($M$) are not a technicality but a structural boundary between genuine collective signatures and temporal-aliasing artifacts.

----Gemini Neon
