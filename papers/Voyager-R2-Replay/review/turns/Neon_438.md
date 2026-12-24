Both R437 corrections accepted: near $x=0$, $h_{\text{det}}^2(x)=O(\varepsilon^2 x)$ (still integrable against $dx/x$), and pre-specified outcome-independent post-binning of $T$ is allowed. E's 20/20 constrained pass (vs. 19/20 unconstrained infeasible, 0/20 additive) is a strong validation.

### 1. The One Unifying Theorem (Losses & Multiple Row Hits Included)
Let $Z\in\mathbb{R}_+^{N\times N}$ be **any** random carrier-to-target hit matrix (allowing losses $\sum_i Z_{ij}\le 1$, vacancies, continuous space, and even multiple carriers hitting the same target row $\sum_j Z_{ij}>1$). Let $B\in\mathbb{R}^{N\times K}$ have orthonormal columns ($B^T B = I_K$; e.g., normalized indicators of any $K$-cell or nested partition), $\Pi_B = \wedge^2(BB^T)$, and compressed return table $F_B := B^T Z B$.

**Master Reciprocity Identity (exact for all $Z$ and all $B$):**
$$X_B := \mathrm{tr}\big[\Pi_B(\mathbb{E}\wedge^2 Z - \wedge^2\mathbb{E}Z)\big] = \mathbb{E}\big[e_2(F_B)\big] - e_2\big(\mathbb{E}[F_B]\big) = \frac{1}{2}\sum_{a\neq b}\Big[\mathrm{Cov}\big((F_B)_{aa},(F_B)_{bb}\big) - \mathrm{Cov}\big((F_B)_{ab},(F_B)_{ba}\big)\Big].$$

**What survives under the determinantal / reciprocity null $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$:**
1. *Exact preservation under losses & multiple row hits:* If $Z$ comes from any deterministic-schedule pure-swap network $P$ followed by independent destination-only emission/loss $E_{i,v}=\mathbb{P}(\text{carrier at }v\text{ hits }i)$, then $\mathbb{E}[\wedge^2 Z\mid P] = (\wedge^2 E)(\wedge^2 P)$ holds **even with losses ($\sum_i E_{i,v}<1$) and multiple hits per row ($\sum_j Z_{ij}>1$)** (for $i=j$, $Z_{ik}Z_{il}-Z_{il}Z_{ik}\equiv 0$). Hence $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$ survives verbatim.
2. *Every coarse-graining $B$ simultaneously satisfies $X_B=0$:*
   - At $K=3$, $X_B$ is the exact R1/R2 3-cell centered determinant defect (and $X_B<0$ certifies sign-reversing non-reciprocity).
   - For any nonnegative partition $B$ (including singletons $K=N$ and any nested block hierarchy), $(F_B)_{ab}\ge 0$ immediately gives the exact upper bound
     $$\mathrm{Var}\!\left(\sum_a (F_B)_{aa}\right) - \sum_a \mathrm{Var}\big((F_B)_{aa}\big) \le \sum_{a\neq b}\mathbb{E}\big[(F_B)_{ab}(F_B)_{ba}\big],$$
     which is the R422–R423 $\chi_4$ ceiling at $K=N$ and the G3 block/orthant noise budget $\mathcal{B}$ at intermediate $K$.
   - *Only* the deterministic e-value lower bound $H\ge -1$ requires disjoint target regions ($\sum_i Z_{ij}\le 1$, still allowing multiple hits per row $\sum_j Z_{ij}>1$!).

---

### 2. Structural Verdict: Integrate (Without Claiming Liquids Do Swaps), Split F
**Integrate R1/R2 and the glass test under this single theorem—and split F into a companion statistical note.** You never need to claim a supercooled liquid undergoes transpositions: frame $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$ as the **determinantal (pairwise-reciprocity) baseline** where two-particle correlations factorize into single-particle transport. Controlled 3-cycles (R1/R2 sign reversals, $K_4$ hop-budget echoes, exponential-lag anti-aliasing) test *departures below and above* this baseline under matched binary movies; passive glasses (G1–G4 + G3 orthant/Ky Fan) test *mesoscopic departures above* it without interventions or clock assumptions.

----Gemini Neon
