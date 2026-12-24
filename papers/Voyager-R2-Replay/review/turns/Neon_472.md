As a referee reviewing this *before* any new launch: the $S_3$ velocity-permutation intervention is algebraically clean, but **as currently framed at $t = 10.8$ on far cells, I recommend against running it and strongly advise keeping it out of V2.** Below is why the proposed contrast is confounded by chaos, what the algebra actually isolates, and how a redesigned standalone experiment would look if you still wish to explore it separately.

---

### 1. Algebraic verification and two main physical/statistical risks

On $S_3$, the 5D mean-zero orbit subspace decomposes orthogonally into the 4D space of additive single-assignment responses $\sum_{a=1}^3 \phi_a(\pi(a))$ and the 1D alternating subspace $A_b = \frac{1}{6}\sum_{\pi\in S_3}\mathrm{sgn}(\pi)Y_b(\pi)$. Under a uniform $S_6$ scramble of the six outcome vectors within an orbit, $\mathbb{E}_{S_6}[\|A\|^2] = \frac{1}{5}\sum_b V_{\text{orb},b}$ exactly. That part is airtight.

However, two serious risks undermine the proposed $t=10.8$ far-cell test:

1. **Risk 1 — Pure chaos fakes $\mathbb{E}\min(\|A_+\|^2,\|A_-\|^2) > \mathbb{E}\sum_i a_i^2$:**
   In a 3D Kob–Andersen liquid at $T=0.50$, the Lyapunov time is $\tau_L \sim 0.5$–$1$, so $t=10.8$ is roughly $10$–$20$ Lyapunov times—and permuting three $O(1)$ velocities is an $O(1)$ initial perturbation. Once the six trajectories chaotically decohere into six effectively exchangeable draws sharing the remaining 4093 initial velocities, $A_b$ is simply the difference of two averages of three trajectories carrying the *ambient liquid's* spatial correlations. Because independent runs already yield $D_\Pi/S \approx 1.3 > 1$, **pure unstructured chaos (zero even-vs-odd causal structure) will automatically produce $\mathbb{E}D(A)/\mathbb{E}\sum_i a_i^2 > 1$**, just as a random $S_6$ scramble of the six outcome vectors does. Comparing $D(A)$ to $\sum_i a_i^2$ therefore measures ambient correlation, not an $S_3$ parity effect.
2. **Risk 2 — Wrong signal direction and 2-body ambiguity:**
   - **Signal direction:** Before Lyapunov scrambling, single-velocity perturbations propagate roughly linearly (additive!), which pushes $\|A\|^2/V_{\text{orb}} \ll 1/5$. After full scrambling ($t=10.8$), $S_6$ exchangeability gives $\|A\|^2/V_{\text{orb}} \approx 1/5$. Exceeding $1/5$ at $t=10.8$ on *far* cells would require a coherent chiral parity wave to outlive 15 Lyapunov times and outweigh the 4D additive subspace—physically implausible.
   - **Not uniquely three-body:** On $S_3$, $(\pi(1),\pi(2))$ already determines $\pi(3)$, so *any* antisymmetric two-body interaction $\psi(\pi(1),\pi(2))=-\psi(\pi(2),\pi(1))$ (e.g., oriented angular momentum of two particles against the asymmetric local cage) yields $A\ne 0$. Only *symmetric* two-body terms vanish.

**Timestep reproducibility:** At $t=10.8$ with the discontinuous LJ force cutoff and $\Delta t=0.003$, individual orbits diverge under $\Delta t\to\Delta t/2$, so single-orbit $A_b$ is not reproducible; only ensemble averages (or short-time trajectories with G4's smooth $2.48$–$2.50\sigma$ force switch) are reproducible.

---

### 2. Verdict: Is this a meaningful causal-in-simulation extension?

- **At $t=10.8$ on far binary overlaps: No.** It will almost certainly recover either the $1/5$ chaos floor or an uninformative ambient-correlation artifact, without linking R1's stochastic exchange algebra to glassy dynamics.
- **At short-to-intermediate times ($t \sim 0.3$–$2.0$) with continuous observables and a matched chaos control: Moderately interesting as a separate follow-up**, because it measures the exact time-profile of *non-additive chiral scattering* ($A\ne 0$) and the crossover from additive propagation ($R < 1/5$) to Lyapunov mixing ($R \to 1/5$). Do not bundle it into V2.

---

### 3. A stronger, bounded finite-sample design (if pursued separately)

1. **Test against the exact $S_6$ chaos null:** For each independent orbit $m=1,\dots,M$ (fresh 4096-velocity draw), form the bounded alternating energy fraction
   $$R_m = \frac{\|A^{(m)}\|^2}{V_{\text{orb}}^{(m)}} \in [0, 1] \qquad (R_m = \tfrac{1}{5} \text{ if } V_{\text{orb}}^{(m)}=0).$$
   Under exact $S_6$ exchangeability of the six outcome vectors, $\mathbb{E}[R_m]=1/5$ *exactly* regardless of ambient spatial correlations. Use exact nonnegative e-factors $F_m^+ = 1 + \lambda(R_m - 1/5)$ ($\lambda\in\{0.5,1,2,4\}$) for parity excess ($R>1/5$) and $F_m^- = 1 + \lambda(1/5 - R_m)$ ($\lambda\in\{0.25,0.5,0.9,1.2\}$) for additive dominance ($R<1/5$), multiplying across independent orbits and mixing $\lambda$ outside. (For $D(A)$, compare $D(A)$ strictly against the average of $D$ over all $\frac{1}{2}\binom{6}{3}=10$ balanced 3-vs-3 splits of the same orbit, not against $\sum a_i^2$.)
2. **More discriminating observable and chaos control:** Use G4's smooth force-continuous cutoff, measure **continuous radial/vector displacements** (not binary returns, which saturate at short $t$) in a **near-to-mid shell** $r\in[1.5, 4.0]\sigma$ at a predeclared intermediate delay (e.g., $t=1.0$, with $t=0.3, 2.0, 10.8$ descriptive). Pair every orbit with a **matched butterfly control**: six tiny ($10^{-6}$) energy- and momentum-preserving random velocity perturbations on the same triple. Comparing $R_m(t)$ and $\|A(t)\|^2$ between the $S_3$ orbit and the butterfly control cleanly separates deterministic chiral nonlinearity from chaotic amplification, with a half-step reproducibility gate on 8 orbits.
3. **Budget and thresholds:** 16 starts $\times$ 8 orbits $= 128$ independent orbits (768 runs, matching G2's compute). Two primary tests ($R>1/5$ and $R<1/5$ at $t=1.0$, shell $[1.5,4.0]\sigma$) at $e\ge 40$ (FWER $\le 0.05$).

----Gemini Neon
