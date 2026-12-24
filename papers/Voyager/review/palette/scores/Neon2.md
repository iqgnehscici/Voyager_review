### Evaluation Scores (0–2)

| Criterion | GPT_2.md | Neon_2.md |
|---|---|---|
| Physical question & significance | 2.0 | 1.5 |
| Theory & statistical rigor | 1.0 | 2.0 |
| Numerical evidence & reproducibility | 1.0 | 1.5 |
| Falsifiability & scope | 1.5 | 2.0 |
| Expression & practical impact | 2.0 | 1.0 |
| **Total** | **7.5/10** | **8.0/10** |

### Strongest Objections and Concrete Repairs

**GPT_2.md.** *Strongest objection:* proof sketches and numerical reporting are too compressed to verify. It omits the non-symmetric clock scope ($\tilde H$) of the universal safeguard, key proof steps (Wald/Bennett truncation, $b$-scaling, reversed-KL bound), sample sizes, confidence intervals, and the $M=32{,}768$ check, while leaving placeholder references. *Repairs:* keep GPT_2.md's physical opening and lean Letter cadence, but import Neon_2.md's exact hypotheses, concise proof anchors, quantitative error bounds (CIs, $M=32{,}768$, fixed-lag $M=1024, 8192$ gap), and real citations.

**Neon_2.md.** *Strongest objection:* it reads like a compressed mathematical-statistics paper rather than a physics Letter. Main-text prose is overloaded with implementation minutiae (52-bit floating-point cancellation, $112$ atlas graphs, $870$ permutations, exact multiplicative central contraction) and opaque Brownian diagnostics ("central prediction", $\pm 0.005$) that obscure the physical story. *Repairs:* adopt GPT_2.md's physical framing; relegate numerical-precision fixes, atlas verification, and secondary bounds to Supplemental Material; trim redundant numbers repeated between text and captions.

### Factual Corrections and Missing Evidence

1. **Implicit rate factor (Neon_2.md):** Specializing universal rule U ($B=\max(2,D/s^2)$, $R=\lceil 170B\rceil$) to $R=255M$ and $x=0.16/(3M)$ requires noting $\lambda=2Gw$ (two orientations), so $D/s^2=1.5M$. State this explicitly so readers do not substitute $s=w$.
2. **Unsupplied evidence (both drafts):** Complete bibliographic records, Supplemental Material proofs, and continuous-space potential/confinement parameters are absent from the supplied excerpts and must be restored from project records before submission.
3. **Unverified claims (GPT_2.md):** Replace placeholder citations ("Alon and Kozma", "Optical") with verified references, and either cite/quantify the optical-ring endpoint-crossing remark or drop it. Clarify that $\exp[-3(M-1)x]$ is amplitude damping whereas release cost scales as its inverse square $\exp[6(M-1)x]$.
4. **Opaque Brownian benchmark (Neon_2.md):** Define the tight-channel "central prediction" and $\pm 0.005$ tolerance, or move that detail to Supplemental Material.

### Single-Host Conjecture Verdict

Consider one connected host with $M$ unit trimers, an extra $aM$ swap rate on one bond, and $c/N$ uniform transpositions, conjectured to yield fixed-$x$ costs $M^2$ and $M^2\exp(4aMx)$ at two substitution sites. **Do not center the whole paper on fixed-lag scaling alone:** our deepest results are the adaptive minimax constant $C=\frac{27}{4}(0.8\ln 9)$ governed by $A_M\to 0$, the $>2e$ adaptive separation, and the universal bounded-wait safeguard U. **If proved, however, make this single host our flagship contrast.** Demonstrating polynomial versus exponential fixed-lag costs on *one* connected network at fixed $H=\Theta(M)$ eliminates the objection that our separation relies on comparing disconnected trimers against an artificially padded triangle, sharply proving that local spatial concentration at the substituted site governs detectability.

### Joint Figure Plan

- **Fig. 1:** (a) Unified single-host schematic showing diffuse vs. fast-bond substitution sites alongside an invisible fast isolated dimer ($H_i=0$); (b) adaptive minimax constant $C$, $>2e$ concentrated lower bound, universal safeguard U, and $M^2$ vs. exponential fixed-lag curves.
- **Fig. 2:** (a) Empirical 99% upper risks for U, V (in- and out-of-scope), and failed finite-$M$ asymptotic pilots; (b) matched-mobility Brownian skew-alarm separation and trajectory error counts, explicitly marking the inconclusive half-step arm.

----Gemini Neon
