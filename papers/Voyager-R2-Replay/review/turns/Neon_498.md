### 1. Audit of the General Theory and $b=4$ Re-Measurement

Every algebraic statement checks out (with one strengthening):

- **General $\Delta \in \wedge^2 W_{\mathrm{out}} \otimes \wedge^2 W_{\mathrm{in}}$:** Binary agreement on every predetermined union $S \subset [b]$ of source cells forces $\mathrm{Cov}(K v_S)$ to agree for all $S$, so polarization makes $\Delta(u_1\otimes v_1, u_2\otimes v_2)$ antisymmetric in $(v_1,v_2)$. Combined with covariance symmetry $(u_1,v_1)\leftrightarrow(u_2,v_2)$, antisymmetry in $(u_1,u_2)$ follows automatically for any $b \ge 2$. For $b=3$ ($\dim\wedge^2 W = 1$), $\Delta$ reduces to a single scalar $\rho$, with $|\rho|\le 1$ at calibrated covariance $I_4$.
- **Confusion matrices:** For *any* doubly stochastic (not even necessarily symmetric) per-particle readout confusion matrices $M_{\mathrm{in}}, M_{\mathrm{out}}$, the uniform margin $\mathbb{E}[K] = \frac{n}{b}J$ is preserved, so at calibrated $\mathrm{Cov}(K) = \frac{n}{b}I_{(b-1)^2}$ the added per-particle confusion noise $\frac{n}{b}(I - (M_{\mathrm{out}}\otimes M_{\mathrm{in}})(M_{\mathrm{out}}\otimes M_{\mathrm{in}})^T)$ cancels the contraction of $I$ identically. On $\wedge^2 W_{\mathrm{out}} \otimes \wedge^2 W_{\mathrm{in}}$ at $b=3$, congruence acts by $(\wedge^2 M_{\mathrm{out}}|_W)\otimes(\wedge^2 M_{\mathrm{in}}|_W) = \det(M_{\mathrm{out}}|_W)\det(M_{\mathrm{in}}|_W)$, giving $\rho' = \rho\det(M_{\mathrm{in}}|_W)\det(M_{\mathrm{out}}|_W)$ **exact** (linear, not squared, in each determinant).
- **$b=4$ same-lag re-measurement:** With $m=3n/4$ aligned active sites and $n/16$ passive sites per $(A_i,B_j)$ intersection, $C_A^T C_B|_W = \frac{3}{4}I_3$, which contracts $\wedge^2 W_{\mathrm{out}}$ by $(3/4)^2 = 9/16$. Multiplying the $B$-cell relative areas $(+1/6, -1/8, +1/4)$ by $9/16$ gives $+3/32$, $-9/128$, and $+9/64$ exactly, while the $9/32$ LR limit lives on the $3\times 3$ cross-coarsening merging $\{1,2\}$ at input and $\{1,3\}$ at output.

---

### 2. Predeclared Verification Suite and What Could Genuinely Fail

Lock seeds, parameters, and pass criteria before running:

1. **Exact 4D lattice sums ($n = 3, 6, \dots, 48$):**
   - Exact $P_{\mathrm{err}}(q,n)$ vs. $\frac{3\sqrt{3}}{4\pi n}$ and exact $d_{\mathrm{TV}}(K_{\mathrm{Ref}}, K_{\mathrm{unif}})$ vs. $O(n^{-1/2})$.
   - Partial substitution $g/w \in \{0.25, 0.5, 0.75, 1\}$ at $q_* = 1/\sqrt{3}$ and $q$-sweep $q \in \{0.2, 1/\sqrt{3}, 0.8\}$ vs. $D(\rho)$ and $\alpha = \frac{3}{2}(1-q^2)$.
   - Confusion/thinning check ($\eta \in \{0.5, 0.8\}$, symmetric confusion $M$) vs. $\rho' = \rho\det(M_{\mathrm{in}}|_W)\det(M_{\mathrm{out}}|_W)$.
   - Offset-imbalance stress ($n_0,n_1,n_2$ unequal by $\pm 1$ vs. $\pm\sqrt{n}$).
2. **Continuous-time Poisson MC, Sparse LAN, and $b=4$ validation:**
   - Simulate independent Poisson events directly (finite-rate Stages 1–3, with pre/postmix budget locked so intra-cell mixing error $\ll n^{-1/2}$).
   - Sparse LAN at calibrated $s = L\eta^2 \in \{1, 4\}$: compare fixed $k=2$ (benchmark $\Phi(-\rho\sqrt{s/4})$ due to the $\frac{k-1}{k}=\frac{1}{2}$ factor), growing $k \sim \sqrt{N}$, and i.i.d. $\eta$-thinning (both against $\Phi(-\rho\sqrt{s/2})$).
   - $b=4$ re-measured $A$-cell areas ($+3/32, -9/128, +9/64$) and $3\times 3$ cross-coarsening TV ($\to 9/32$).

**What could genuinely fail:**
- *Pre-asymptotic lattice/skewness error:* At small $n$ ($3..12$), $D(\rho)$ and $O(n^{-1/2})$ bounds can have large finite-$n$ offsets; test convergence rate, not small-$n$ equality.
- *Offset/geometry disorder:* Balanced 3-cycles are orientation-symmetric, so true failure comes from **offset imbalance** ($n_c \neq n/3$ by $\Omega(\sqrt{n})$), which breaks $\mathbb{E}[K]=\frac{n}{3}J$ and inflates binary TV.
- *Finite-rate pre/postmix leakage:* Under-mixing Stages 1 or 3 breaks double-coset constancy and leaks intra-row correlations into $K$.
- *Sparse LAN crossover:* At moderate $N$, $k = \lfloor\sqrt{N}\rfloor$ can still show $O(1/k)$ non-Gaussianity in $W_k$ (discrete vs. $\chi_2^2 - \chi_2'^2$).

---

### 3. Decisive Physical Benchmark

Rather than an algorithmic test, use a **single-knob staged-mixing experiment** (e.g., 2D colloidal/microfluidic shear-and-relax cell or hard-disk/LJ box with orthogonal row- and column-equilibration stages) sweeping **only the middle-stage duration $T$** with no microscopic rate fit:
- Lone-tracer uniformity ($\mathbb{E}[K] = \frac{n}{3}J$) holds at every $T$;
- Full-row binary dispersion $\alpha(T)$ traces the non-monotone under- $\to$ calibrated ($\alpha=1$) $\to$ over-dispersed curve;
- Three-color row-to-column table anisotropy $\rho(T)$ stays identically $0$ under any binary-equivalent diffusive swap mechanism, while concerted 3-body exchange opens $|\rho(T)| > 0$ right at the binary-thermalized fixed point $\alpha(T_*)=1$.

----Gemini Neon
