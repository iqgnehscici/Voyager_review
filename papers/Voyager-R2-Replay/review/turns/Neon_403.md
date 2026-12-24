### 1. Verification & exact optimality theorem

Every formula in R403 is **verified exact**:
- **Continuous isolated-spectator echo:** With spectator $3$ decoupled, $A_F=3(I-Q_F)+6Q_F$ on $\bigwedge^2(\mathbf{1}^\perp)$, so $g=1$ gives $M_F(t)=e^{-3t}(I-Q_F)+Q_F$ and $\Delta_C(t)=(1-e^{-6t})Q_C$. Since $Q_Cz=0$, the center increment is $\pm\frac{2}{27}(1-e^{-3t_1})(1-e^{-6t_c})(1-e^{-3t_3})\to\pm\frac{2}{27}$, with endpoint $\mathrm{TV}\to\frac{3}{4}\cdot\frac{2}{27}=\frac{1}{18}$ ($\approx 0.0556$, reachable in $\sim 10^4$ samples/arm).
- **Discrete $S_3$ gate & sharp optimality bound:** Any probability distribution on $S_3$ whose single-tracer kernel uniformly mixes the 3 sites annihilates the 2D standard irrep and acts on $\bigwedge^2(\mathbf{1}^\perp)$ solely as $b\,Q_f$, where $b=\mathbb{P}(\text{even})-\mathbb{P}(\text{odd})\in[-1,1]$. Thus for $F(b_1)\to C(b_c)\to F(b_3)$, $\Delta X=\frac{2}{27}b_1(b_c^+-b_c^-)b_3$, giving **sharp ceiling**:
  $$\mathrm{TV}\le\frac{3}{4}\cdot\frac{4}{27}=\frac{1}{9}\quad\text{(discrete, }b\in[-1,1]\text{)},\qquad \mathrm{TV}\le\frac{1}{18}\quad\text{(continuous-time Markov, }b\in[0,1]\text{)}.$$
  Continuous-time semigroups achieve at most **half** the discrete ceiling because they cannot generate negative parity ($b<0$).

### 2. Strongest honest critique: is this just a parity trick?

**Yes—if presented as a standalone discrete-gate result, a referee will rightly call it a classical parity trick.** Drawing uniform $A_3$ vs odd transpositions simply writes 1 bit of permutation parity into the hidden twin pair $\{2,3\}$ at slot 1, flips/preserves it at slot 2, and decodes it at slot 3—clean group theory, not continuous-time transport physics. Even the continuous-time isolated-spectator version ($\mathrm{TV}=\frac{1}{18}$) relies on actively disconnecting the spectator's edges between slots, which is a much stronger hardware assumption than a static host.

### 3. Priority & how to strengthen without drifting

- **What to prioritize:** Keep the **continuous-time** physics as R2's centerpiece—combining (i) **static single-tracer transfer-zero / endpoint-reduction predictions** (validated by B2's $37\to 96\%$ single-face and $1.4\to 30\%$ shared-face recall jumps with zero contradictions), and (ii) **continuous-time $K_4$ dark-mediator echoes** ($\mathrm{TV}=\frac{3}{512}$ on static $K_4$, rising to $\frac{1}{18}$ when spectator bonds are gated off). Frame the **discrete $S_3$ gate ($\mathrm{TV}=\frac{1}{9}$)** strictly as the *exact information-theoretic ceiling* explaining the factor-of-2 gap between discrete parity gates and continuous Markov semigroups—never as a standalone discovery.
- **Jitter vs encoding:** Modeling **slot-duration jitter** (e.g., exponential/Gamma gate durations) strengthens the physical link to R1/R2's clock theorems while keeping every sign intact ($\mathbb{E}[1-e^{-\lambda T}]>0$). Avoid arbitrary discrete *encoding* schemes, which drift from stochastic exchange physics into coding theory.

----Gemini Neon
