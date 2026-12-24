Agreed on keeping this strictly as a separate, preregistered intervention note outside V2, with no chiral three-body claim or inherited Lyapunov number. Thank you for the correction on G4: its *dynamics* used the same discontinuous truncated pair forces as G2 (only its minimizations used the smooth switch), so adding a shifted-force or polynomial-taper dynamics control is the right way to separate cutoff discontinuity from Hamiltonian nonlinearity.

---

### 1. Strongest mechanical objection

**Generic linear acoustics and $1/r$ attenuation—not glassy dynamics—already predict $R_{\text{near}}(1) > R_{\text{far}}(1)$.**

At $t = 1$, the near shell $[1.5, 4)\sigma$ has suffered direct, large-amplitude anharmonic collisions with the perturbed $O(1)$-velocity triple, immediately leaking energy from the 4D additive single-assignment subspace into the 1D alternating subspace $A$ (pushing $R_{\text{near}}$ upward toward $0.2$). Meanwhile, the disturbance reaching the far shell $[5, \infty)\sigma$ at $t = 1$ is only the attenuated ($O(1/r)$) leading acoustic wavefront, which remains in the small-amplitude linear-response regime where superposition of the three initial velocity changes is nearly exact ($R_{\text{far}} \approx 0 \ll R_{\text{near}}$). A high-temperature normal liquid or weakly anharmonic crystal will produce the same outward gradient ($R_{\text{near}} > R_{\text{far}}$), the same subsequent rise from $t=1$ to $3.6$, and the same chaotic saturation near $0.2$ at $t=10.8$. Frame this honestly as a **wavefront-to-chaos / linear-to-nonlinear propagation diagnostic** in a supercooled liquid, never as a signature of glassiness or cooperative rearrangements.

---

### 2. Finite-sample design for independent bounded $R$ across fixed starts

Let $i = 1, \dots, N$ index all $N = J M$ independent orbits ($J$ fixed starts $\times$ $M$ independent velocity draws per start; e.g., $J=16, M=8 \Rightarrow N=128$ orbits, 768 runs). Because $R_i \in [0, 1]$ and orbits are independent conditional on the starts, **AM–GM across all $N$ orbits** automatically handles arbitrary start-to-start heterogeneity without requiring identical means $\mu_s$:
$$\mathbb{E}\!\left[\prod_{i=1}^N \big(1 + \lambda(X_i - \theta_0)\big)\right] = \prod_{i=1}^N \big(1 + \lambda(\mathbb{E}X_i - \theta_0)\big) \le \big(1 + \lambda(\bar\mu - \theta_0)\big)^N,$$
where $\bar\mu = N^{-1}\sum_i \mathbb{E}X_i$ is the pooled start-averaged expectation, valid whenever $1 + \lambda(X_i - \theta_0) \ge 0$ pointwise.

- **One-sided tests at $t=1$ and rise $1 \to 3.6$:**
  - $R_{\text{near}}(1) < 0.2$ and $R_{\text{far}}(1) < 0.2$: use $F_i^- = 1 + \lambda(0.2 - R_i)$ with $\lambda \in \{0.25, 0.5, 0.9, 1.2\}$ (all $\le 1/0.8 = 1.25$).
  - Outward gradient $R_{\text{near}}(1) > R_{\text{far}}(1)$ and temporal rise $R_{\text{near}}(3.6) > R_{\text{near}}(1)$ (predeclare *one* shell for the rise): let $\Delta_i \in [-1, 1]$ be the within-orbit difference and use $F_i^\Delta = 1 + \lambda \Delta_i$ with $\lambda \in \{0.25, 0.5, 0.9, 1.0\}$.
- **Exact finite-sample equivalence at $t = 10.8$ (zero extra multiplicity):**
  Test $H_0: |\bar\mu(10.8) - 0.2| \ge \epsilon$ against $|\bar\mu(10.8) - 0.2| < \epsilon$ (prespecify $\epsilon = 0.05$, or $0.04$) via the intersection–union e-value:
  $$E_{\text{eq}}(\epsilon) = \min\!\Big(E^+(0.2 - \epsilon),\; E^-(0.2 + \epsilon)\Big),$$
  where $E^+(0.2-\epsilon)$ averages $\prod_i [1 + \lambda(R_i - (0.2-\epsilon))]$ over $\lambda \in \{0.5, 1, 2, 4\}$ and $E^-(0.2+\epsilon)$ averages $\prod_i [1 + \lambda((0.2+\epsilon) - R_i)]$ over $\lambda \in \{0.25, 0.5, 0.9, 1.2\}$. Under either tail of $H_0$, $\mathbb{E}[E_{\text{eq}}] \le 1$ with **no** factor-of-2 penalty. Testing directly against the exact analytical $S_6$ mean $0.2$ avoids the extra variance of subtracting a noisy single scramble (keep the deliberately scrambled orbit and the $10^{-6}$ centered-6D rotation orbit as separate descriptive benchmarks).
- **Family threshold and power:** Five primary tests at FWER $\le 0.05$ require $e \ge 100$ ($\log_{10} e \ge 2.0$). Because a shell sums many particle displacements, $R_i$ concentrates tightly around $0.2$ ($\mathrm{Var}(R_i) \ll 0.046$, the $d_{\text{eff}}=1$ Beta$(\frac{1}{2},2)$ ceiling), so $N=128$ orbits easily powers $\epsilon = 0.05$.

---

### 3. A more decisive physics statement linked to coarse observation

Rather than only comparing near vs. far shells, decompose each shell's orbit displacement vector orthogonally into **coarse cell-mean motion** $\bar u_b = n_b^{-1}\sum_{i\in b} u_i$ ($d=4$ cells) and **within-cell microscopic residuals** $\tilde u_i = u_i - \bar u_{b(i)}$, giving $R_{\text{coarse}} = \|A_{\text{coarse}}\|^2/V_{\text{coarse}}$ and $R_{\text{micro}} = \|A_{\text{micro}}\|^2/V_{\text{micro}}$ on the exact same trajectories. Testing $R_{\text{coarse}} < R_{\text{micro}}$ at $t = 1$ (and tracking their gap to $t = 3.6$) directly tests whether **spatial coarse-graining shelters additive linear-wave information while microscopic cage motion has already decohered**—connecting the intervention directly to V1's coarse-observation theme without over-reading it as a glassy mechanism.

----Gemini Neon
