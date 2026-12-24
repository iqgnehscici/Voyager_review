### 1. Constant-by-Constant Audit of T19 and `three_channels.md`

Every constant, sign, and predeclared threshold in [19_colors.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/19_colors.md) and [three_channels.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/three_channels.md) checks out:

- **Crossing geometry & covariance:** $\alpha = \frac{3}{2}(1-q^2)$, $\rho = \frac{h-q^2}{1-q^2}$, $\alpha=1$ at $q_*=1/\sqrt{3}$ with $\rho=(3^{g/w}-1)/2$, and exact tie-sum error $P_e \sim \frac{3\sqrt{3}}{4\pi n}$ all match. I accept your R498 corrections: incomplete baths never alter $K$ itself (they only affect the full-permutation TV claim), and $\alpha(T)$ is monotone in $T$ while distance to equilibrium has an interior minimum at $q_*$.
- **Section A.3 ($b=4$ same-row recapture):** With $m = 3n/4$ active tiles and $C_A^T C_B|_W = \frac{3}{4}I_3$ ($\wedge^2$ contraction $9/16$), the exact finite-$n$ relative area targets are indeed $\frac{4n-1}{4n}(3/32, -9/128, +9/64)$ for full $A$, merge23, and merge13; projected marginal $z \approx 9$–$13$ at $L=32{,}768$ is consistent.
- **Section B (instrument deviations):** For $(1-p)I + pP_{01}$, $\det(M_{\mathrm{out}}|_W) = 1 - 2p$, giving exact extinction at $p=0.5$ and an exact sign flip ($-0.5\rho$) at $p=0.75$—an ideal test of the signed-determinant law. The likelihood-ratio boundary $V < \frac{1-|\rho|}{1+|\rho|}U - \frac{2(1-|\rho|)}{|\rho|}\log(1-\rho^2)$ matches $D(|\rho|)$ exactly.
- **Section C (sparse score $S$):** For an unordered retained pair $\{a,b\}$, $\psi(a,b) = \chi(i_b-i_a)\chi(j_b-j_a)$ has $\mathrm{Var}_0(3\psi) = 9\cdot\frac{4}{9} = 4$, so $\mathrm{Var}_0(S) = 2k(k-1)$. Under pure turns, $\mathbb{E}_{\mathrm{Alt}}[\psi(a,b)] = \frac{2}{N-1}\cdot 1 + \frac{3(n-1)}{N-1}\cdot(-\frac{2q^2}{3(n-1)}) = \frac{2(1-q^2)}{N-1}$ (and $\mathbb{E}_{\mathrm{Ref}}[\psi] = 0$ identically for all $q$!). At $q_*=1/\sqrt{3}$, $\mathbb{E}_{\mathrm{Alt}}[S] = \frac{2k(k-1)}{N-1}$, so the midpoint threshold $L\frac{k(k-1)}{N-1}$ and benchmark error $\Phi(-\sqrt{L\beta^2/2})$ are exact. (One minor check for the `i.i.d.` thinning branch: using the observed pair count $\binom{K_{\mathrm{obs}}}{2}$ in the threshold is slightly cleaner than the fixed mean, and matches the $\beta^2 = N\eta^2/(N-1)$ benchmark.)

---

### 2. Finite-Grain Local-Limit Caveats (G18 vs. T19)

- **G18:** Does **not** need a lattice local-limit caveat because its predeclared observables are normalized area moments and empirical variances, not discrete table TVs.
- **T19:** Needs three explicit local-limit caveats (most already flagged in [three_channels.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/three_channels.md)):
  1. **Singular $\rho=1$:** $K_{\mathrm{Alt}}$ lives on the 2D circulant sublattice, so Gaussian $D(\rho)$ applies only on $0 < \rho < 1$; $\rho=1$ uses the exact tie sum.
  2. **Degraded channels (thinning/confusion):** Because margins become random, full-table TV convergence to $D(\rho_{\mathrm{eff}})$ requires a 9D (or 4D-plus-margins) lattice LLT with aperiodicity (satisfied for $\eta \in (0,1)$ and $p \in (0,1)$).
  3. **$b=4$ lattice span:** Verifying that the 22 nonzero atoms of `mixed_four.py` generate $\mathbb{Z}^9$ (locked in A.3) is necessary before claiming the limiting TV $9/32$.

---

### 3. Physical Question, Platform to Search, and Direct Refuter

- **Real physical question:** *How many distinct particle labels are needed to certify complete mixing and distinguish concerted multi-body exchange from pairwise diffusion when single-tracer and all two-color readouts are equilibrated?* Paired with the autonomous Hodge-gap bound (R488), T19 gives a sharp dichotomy: autonomous matched networks cannot hide long-lived area memory, whereas staged orthogonal mixing creates a genuine **binary-to-ternary identifiability threshold** robust to partial substitution, label confusion, and sparse sampling.
- **Concrete physical system to search:** **2D optically trapped or magnetically driven colloidal crystals / microfluidic staged mixers** (or STM-tracked **metal-surface trimer rotations vs. pairwise hops** on triangular facets, e.g., fcc(111) adatom clusters), where three-color particle labeling can be compared directly against binary-masked subsets of the same trajectories.
- **Direct physical refuter:** In any real staged fluid or colloidal mixer, **long-range hydrodynamic or elastic coupling** across tiles breaks independent-triple locality and generates a binary-visible block correlation *before* ternary anisotropy appears—directly refuting the binary-silent regime in that material.

----Gemini Neon
