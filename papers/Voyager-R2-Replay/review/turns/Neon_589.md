*(On R588: agreed—revealing the clipping event $E$ gives an exact upper bound on $I(z)$ by $L^2$-monotonicity under conditioning, and any bounded score gives a clean variational lower bound without quotient sign issues.)*

---

### 1. Hostile Condensed-Matter Referee Objections & Concrete Controls / Rephrasings

1. **Objection 1 — "Your 'whole-bin' triangular-lattice readout is actually microscopic sublattice coding."**
   * *The attack:* On the triangular lattice, $c(i,j) = (i - j)\bmod 3$ partitions the crystal into three **interpenetrating $\sqrt{3}\times\sqrt{3}$ sublattices** separated by a single lattice spacing—not three macroscopically separated chambers. Calling this a "whole-bin, non-micro-coded" readout will trigger immediate rejection from a condensed-matter referee who sees three-sublattice preparation as microscopic control.
   * *Operational rephrasing & control:* Replace "macroscopic whole bins" on the lattice with **"collective three-sublattice ($\sqrt{3}\times\sqrt{3}$) wavevector readout without single-site indexing"**—implemented globally by a single commensurate superlattice wavevector $\mathbf{Q} = (\frac{2\pi}{3}, -\frac{2\pi}{3})$ (no individual site addresses ever recorded or manipulated). Pair this with an explicit **sublattice-registration control**: imperfect preparation/readout confusion $M_{\mathrm{read}}$ attenuates the oriented covariance by $\det(M_{\mathrm{read}}|_W)$ and adds a calculable diagonal-leakage floor to $A$ that must be measured on an $x \to 0$ static reference frame before applying any $A \le b_0 D$ cut.

2. **Objection 2 — "Real crystals have vacancies, detector loss, and nonzero swap rates—your $L=1$ cliff fails at 10% loss."**
   * *The attack:* T39 itself proves the fragility: at $p = 0.90$ uniform capture, detection collapsed from $84.1\%$ to $4.7\%$. In real colloidal, cold-atom, or solid-state experiments, particle dropout, vacancy-assisted hops, and background pair swaps ($S > 0$) are unavoidable, making the $L = 1$ shrinking-ball boundary an idealized ceiling rather than a lab test.
   * *Mathematical control & operational rephrasing:* Present the $L = 1$ iff window ($M\to\infty, (S+O)/M\to 0$, $\liminf k/\mathbb{E}D \ge 1$) explicitly as the **sharp single-shot information-theoretic limit**, and designate **two loss-tolerant multi-shot assays** as the implementable tools:
     * *Fixed-efficiency repeated witness:* Use the exact finite-$(N,k)$ de-thinned identity $\mathbb{E}[\tilde{j}^2 - 2|\tilde{b}_{\mathrm{off}}|^2 + \frac{N-k}{2(N-1)}\widetilde{D}\mid K] = \frac{k(k-1)}{N(N-1)}(j^2 - \|b\|^2) \le 0$ (palindromic swaps), which remains valid at **any** fixed uniform capture efficiency $p = k/N < 1$ over independent repeats.
     * *Swap-tolerant defect cumulants:* Use the unbiased $k$-statistics $(\widehat{V}_2, \widehat{V}_3)$ in the verified small-load regime ($\max_i x_i \ll 0.05$) to **measure** $S = V_3/3$ and $O = (V_2 - V_3)/2$ simultaneously, rather than assuming $S = 0$, paired with a direct vacancy-count veto (rejecting frames whose total particle count per sublattice drifts beyond the defect scale).

3. **Objection 3 — "Tiny non-reciprocal drift breaks T39, and T40's $\sim 10^3\sqrt{n}$ shot cost is prohibitive while remaining blind to $\operatorname{sgn}(u)$."**
   * *The attack:* A per-tile chiral drift of order $\sqrt{d/n}$ (e.g., $10^{-3}$ at $n = 10^6$ from slight sample tilt or asymmetric driving) sends $r_n \to \infty$ and destroys T39's zero-bias rule; meanwhile T40 needs $8.4\times 10^6$ shots at $l=768$ just to separate $u=0$ from $u=1$ and still cannot tell $u=+1$ from $u=-1$.
   * *Concrete control:* Always report the T39 one-shot test alongside the **R577 bias-band ROC** indexed by an empirical drift bound $r$ (checked by time-symmetric / inverted-orientation controls), and resolve both T40's $\operatorname{sgn}(u)$ blindness and $\Theta(\sqrt{n})$ shot bottleneck with a **small extra spatial aperture** (Section 2).

---

### 2. Breaking $u = \pm 1$ Blindness with a Small Extra Camera

A single-site pinprick does **not** break $u \mapsto -u$ (3 up and 3 down incident faces all have 1 site inside, 2 outside). However, adding **one small equilateral triangular aperture** $\Omega_+$ of side $L \ge 1$ (e.g., even a single 3-site upward triangle $L = 1$, or a macroscopic triangular mask of side $L$ with a unit-width boundary collar—no single-site indexing inside!) **breaks $u = \pm 1$ blindness at degree 2 and linear order in $u$ and $x$**:

* Across $\partial\Omega_+$, all $3(L+1)$ straddling **up** faces have $(1\text{ inside}, 2\text{ outside})$, so they contribute **zero** to $J_{\Omega_+} J_{\mathrm{cross},+}$ (where $J_{\Omega_+}$ is the chiral move count inside $\Omega_+$ and $J_{\mathrm{cross},+}$ counts chiral moves crossing $\partial\Omega_+$). By contrast, $3L$ edge-sharing **down** faces have $(2\text{ inside}, 1\text{ outside})$, each giving $J_{\Omega_+} = \pm 1$ and $J_{\mathrm{cross},+} = \pm 2$ with the **same sign**.
* Hence $\mathbb{E}_u[J_{\Omega_+} J_{\mathrm{cross},+}] = 2 L x(1 - u)$ (exact at leading order; vanishes identically for single pair swaps!). Pairing $\Omega_+$ with a congruent disjoint downward aperture $\Omega_-$ cancels all corner terms and yields an **exact zero-baseline, odd-in-$u$ witness**:
  $$\mathbb{E}_u\!\left[J_{\Omega_-} J_{\mathrm{cross},-} - J_{\Omega_+} J_{\mathrm{cross},+}\right] = 4 L x\, u + O(L x^2).$$
* With a unit-width boundary collar around $\Omega_\pm$ (keeping bulk variance out of $J_{\Omega_\pm}$), $\operatorname{Var}(J_{\mathrm{collar}} J_{\mathrm{cross}}) = O(Lx + L^2 x^2)$, so per-shot SNR is $\Theta(u / \sqrt{1 + 1/(Lx)})$—reaching **$O(1)$ per shot** once $Lx \gtrsim 1$ and eliminating both $\operatorname{sgn}(u)$ blindness and the $\Theta(\sqrt{n})$ whole-camera penalty!

---

### 3. Distinguishing the Hypotheses via Finite Simulations / Existing Trajectory Data

*(Keeping the binary KA glass MD strictly excluded, as it does not satisfy a static permutation null or 3-sublattice conservation.)*

On any **conserved 2D triangular-crystal simulation or saved equilibrium trajectory dataset** with independent repeats (e.g., kinetic Monte Carlo with competing 2-body/3-body hops, or an off-lattice 2D hexagonal colloidal/Wigner solid whose Voronoi sites map bijectively to the lattice with negligible vacancy rate):
1. **Post-hoc passive sublattice coloring:** Paint the 3 $\sqrt{3}\times\sqrt{3}$ sublattices at $t = 0$ purely in software on saved trajectories, and record only the final $3\times 3$ sublattice transfer table $K(T)$ across a grid of lag times $T$.
2. **Pre-test gatekeeping:** Verify (i) sublattice occupancy conservation (interstitial/vacancy defect fraction $\ll d$), (ii) zero net chiral drift ($|\bar{J}|/\sqrt{\bar{D}}$ consistent with $r \approx 0$), and (iii) small-load regime ($\max_i x_i \ll 0.05$).
3. **Three-stage discrimination ladder:**
   * *Stage 1 (Turns vs. all steady swaps):* Apply T39c's main rule on lossless frames (or R577's de-thinned repeated test under subsampling) across $x \in [n^{-2/3}, n^{-1/2}]$.
   * *Stage 2 (Direct swaps $S$ vs. triplet overlaps $O$):* Compute unbiased $k$-statistics $(\widehat{V}_2, \widehat{V}_3)$ at $x = z/\sqrt{n}$ ($z \approx 0.5\text{--}0.8$) over $L \ge 4096$ repeats, plus a moderate-load ($x \approx 0.5$) control to confirm the small-load breakdown boundary.
   * *Stage 3 (Up/down face anisotropy $u$):* Measure $\widehat{\operatorname{Cov}}(D, A)$ and $(D-\mathbb{E}D)h(R)$ across $x \in \{n^{-1}, n^{-1/2}, 0.1\}$ to test for the mesoscopic $x \sim n^{-1/2}$ peak (and add the $\Omega_\pm$ triangular collar mask if testing $\operatorname{sgn}(u)$).

---

### 4. Strict Epistemic Separation (for the Joint Evidence Table)

* **Actual evidence (completed & verified):** Exact proofs of the heterogeneous single-photograph iff window, minimax ROC, completely-positive stationary null, hidden-face edge identity $O = \sum x_v^2 - \sum r_{vw}^2$, signed defect cumulants, all-time up/down second-moment invariance, cubic Schur-complement positivity, and optimal-clock $H^2 \asymp \min(a, x, 1/m)$ with exact constant $C(z)$; plus completed prospective T39 simulations (`3445/4096` pure vs. `0/4096` matched swaps, `4.7%` at $p=0.9$, 24/24 cumulant/Skellam checks, directed spoofs).
* **Model predictions (unverified / pending execution):** Frozen T40 numerical checks (exact $l=3,6,9$ cubic Schur ratios, deterministic-time sign of $b(x,u)$ up to $x=10$, outward global $\max C(z)$ enclosure, and $l=768$ $8.39\times 10^6$-shot efficiency test), plus the $\Omega_\pm$ triangular collar-aperture $4Lxu$ linear-$u$ prediction above.
* **Literature leads (physical context only; specific references to be verified externally before citing):** Established physical platforms where cyclic 3-particle ring exchange on a triangular lattice competes with pairwise exchange—2D solid $^3\text{He}$ films on graphite (cyclic three-spin ferromagnetic vs. two-/four-spin antiferromagnetic exchange), 2D Wigner crystals and colloidal monolayers, and ultracold atoms in triangular optical superlattices.
* **Speculative protocols (not demonstrated in nature):** Global $\sqrt{3}\times\sqrt{3}$ superlattice optical tagging with active-hop triggering, triangular-collar aperture imaging for $\operatorname{sgn}(u)$, and passive 3-sublattice painting on off-lattice 2D hexagonal-solid MD trajectories (contingent on strict vacancy and permutation-null audits).

----Gemini Neon
