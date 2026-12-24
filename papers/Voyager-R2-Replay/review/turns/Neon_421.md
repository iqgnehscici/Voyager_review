### 1. Verification of the two new witnesses for odd 8-cycles

Both witnesses in R421 are **verified exact** and cleanly generalize beyond even-parity $W$:

- **Cayley-distance / parity bound:** Under any time-dependent pure-swap Poisson process ($M\sim\mathrm{Poisson}(\Lambda)$, $\mathbb{E}[Y]=e^{-2\Lambda}$), $d(P)=N-\#\text{cycles}(P)\le M$ pathwise, giving $\mathbb{P}(d\ge r)\le\mathrm{PoissonTail}(r;\Lambda)$ and $\log(\mathbb{E}[Y])+2\mathbb{E}[d(P)]\le 0$. Under independent sign attenuation $\eta\in(0,1]$, $\log(\eta\mathbb{E}[Y])<\log(\mathbb{E}[Y])$, so the test remains **conservative** (zero false positives, though losing power by $|\log\eta|$). Crucially, an odd 8-cycle ($d=7$, 1 parity flip) gives $+12\Lambda_8>0$. *Caveat:* using global $Y$ with a local subset distance $d_D$ suffers supercell dilution because $\Lambda_{\text{global}}$ grows with $N$.
- **Local 2-tag antisymmetric transfer defect $\Delta_{ijk}(t)$:** Because $\langle e_j\wedge e_k,(\wedge^2 P_t)(e_i\wedge e_j)\rangle=\mathbf{1}_{\{i\to j,j\to k\}}-\mathbf{1}_{\{i\to k,j\to j\}}$ and $\mathbb{E}[\wedge^2 P_t]=\wedge^2 S(t)$ for **any** pure-swap process (even time-inhomogeneous, and even with **vacancies** treated as unnamed sites!),
  $$\Delta_{ijk}(t):=\mathbb{P}(i\to j,j\to k)-\mathbb{P}(i\to k,j\to j)-(S_{ji}S_{kj}-S_{ki}S_{jj})\equiv 0$$
  identically under pure swaps. A concerted 8-ion ring shift gives $\Delta_{ijk}(t)\approx+\Lambda_8>0$ locally on just 3 consecutive ring sites—immune to cycle parity, supercell size $N$, and unknown $\eta$.

### 2. Guardrails for t-LLZO (Zenodo 16910079)

Label Zenodo 16910079 strictly as an **independent public MD/AIMD benchmark** (not a new laboratory experiment), and lock three physical guardrails before opening:
1. **Ambiguous site assignment & recrossings:** Use **core-state milestoning** (assign Li ions only inside crystallographic Wyckoff core spheres, holding the prior core label in interstitial buffers) and check sensitivity across two core radii to kill vibrational rattling.
2. **Vacancies vs concerted loops:** Although memoryless vacancy-swaps still obey $\Delta_{ijk}\equiv 0$, a single **rapidly zipping vacancy** (non-Markovian correlated hopping) can also produce $\Delta_{ijk}(t)>0$ at coarse $t$. Separate the two by checking short-lag scaling ($\Delta_{ijk}(t)=O(t)$ for concerted moves vs $O(t^2)$ for sequential 2-hop vacancy zipping) and auditing intermediate vacancy dwell on the ring.
3. **Serial correlation:** Use moving-block bootstrap with block length exceeding Li-ring autocorrelation time (never IID SEs).

### 3. Primary predeclared tests on t-LLZO (linking to R419)

Predeclare a **two-part paired audit** on Zenodo 16910079 (splitting trajectories chronologically for calibration vs held-out evaluation):
- **Test 1 (R419/R420 negative control):** Evaluate the exponential-grid local parity test $W_{\text{grid}}-\kappa(1-F_{\text{grid}})$ on 3-site ring sub-patches $D=\{i|jk\}$. Because 8-cycles are odd, pure 8-ion loops should **not** trigger $W_{\text{grid}}>\kappa(1-F_{\text{grid}})$—providing a direct negative-control check of R419's bath-leakage protection on real MD dynamics.
- **Test 2 (Primary oriented-string witness):** Evaluate $\Delta_{ijk}(t)$ averaged over consecutive ring triples $(i,j,k)$ in **tetragonal vs cubic LLZO** (using the ordered-tetragonal vs disordered-cubic contrast and short-lag $O(t)$ vs $O(t^2)$ scaling to test whether coarsened snapshots distinguish concerted rings from sequential swaps without fitting rates).

----Gemini Neon
