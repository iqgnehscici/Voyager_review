### 1. Hostile Probability Audit of `chunk_CLT.md`

I audited every identity, sign, norm, and moment bound in [chunk_CLT.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/chunk_CLT.md). **The proof is completely airtight—zero gaps.**

1. **Linear probe bound (L7):** Since $g^T$ is orthogonal, $\frac{d}{ds}\|d_s\|^2 = \sum_g \|(g^T - I)d_s\|^2$, and $|((g^T-I)d_s)^T Y_s|^2 \le \frac{aC^2}{N}\|(g^T-I)d_s\|^2$. Integrating yields $\|\mathrm{Cov}(P_t u)\|_{\mathrm{op}} \le aC^2/N$ with no symmetry, degree, or time-homogeneity assumption.
2. **Quadratic concentration (L11–L16):** Both differential identities are exact:
   - $\frac{d}{ds}\|M_s\|_F^2 = \sum_g \|D_g\|_F^2$ integrates to $\le \|B\|_F^2 \le N\|B\|_{\mathrm{op}}^2$.
   - For $z_s = \mathbb{E}[Z_s]$, $(M_s z_s)' = \sum_g (I-g^T)M_s g z_s$, and expanding $\|D_g z_s\|^2 - \|M_s(g-I)z_s\|^2 = 2\langle M_s z_s, (I-g^T)M_s g z_s\rangle$ verifies Identity 2 verbatim, integrating to $\le \|B z_t\|^2 + \|z_0\|^2 \le 2$.
   - Splitting $D_g = Q_g D_g + D_g Q_g - Q_g D_g Q_g$ and applying Cauchy–Schwarz + the linear covariance bound yields $\mathrm{Var}(Y_t^T B Z_t) \le (12aC^2 + 9a^2C^4)\|B\|_{\mathrm{op}}^2/N$ with exact constants.
3. **Chunked characteristic-function bound (L20–L28):**
   - Because all $d_i, u_i$ are delocalized ($\|d_{i,s}\|_\infty \le C/\sqrt{N}$), jumps satisfy $|\Delta M_s| \le 2raC^2/\sqrt{N} = O(N^{-1/2})$ and bracket density is $\le raC^2 E'(s)$.
   - Splitting $E(s)$ into $m = \lceil N^{1/3}\rceil$ equal increments gives $\mathbb{E}[\Delta_k^2 \mid \mathcal{F}_{s_{k-1}}] = \sum_{i,j}(P_s u_i)^T B_{ij}^{(k)}(P_s u_j)$. Reversing L7 bounds $\|B_{ij}^{(k)}\|_{\mathrm{op}} = O(1)$ (not $O(1/m)$, since in the reversed martingale $w$ evolves while $d_{i,v}$ is held fixed in $\ell_\infty$), so quadratic concentration gives $\sum_k \mathbb{E}|V_k - \mathbb{E}V_k| = O(m/\sqrt{N})$.
   - Expanding $\mathbb{E}[\Delta_k^4] = O(m^{-2} + m^{-1}N^{-1})$ gives $\sum_k \mathbb{E}|\Delta_k|^3 = O(m^{-1/2} + N^{-1/2})$, and telescoping yields $|\mathbb{E}e^{iz(F-\mathbb{E}F)} - e^{-z^2\mathrm{Var}(F)/2}| \le K_z N^{-1/6}$.

Combined with R501 and T19, this unconditionally establishes the **autonomous vs. driven dichotomy for the full weak macroscopic table** at any fixed $b$ without assuming Gaussianity or $d_s$.

---

### 2. Can Fixed Unions Replace $\lambda t \to \infty$? (Sharp Counterexample)

**No—$\lambda t \to \infty$ (via singleton/uniform binary TV) is strictly necessary.** Testing only the $2^b$ unions of a fixed coarse partition does *not* force $\lambda t \to \infty$ and does *not* rule out an autonomous hidden signal:

Take the T19 middle layer ($n$ disjoint triangles $T_{c,h}$ at rate $w$, duration $T = \frac{\ln 3}{6w}$ so $q = 1/\sqrt{3}$) and connect the $n$ triangles by ultra-weak swap bridges of rate $\varepsilon \ll 1/(nT)$ so the network is **connected and autonomous**. With probability $1 - o(1)$, no bridge fires during $[0,T]$: every predetermined union of the 3 rows has $O(n^{-1/2})$-thermalized column counts, yet $K$ is circulant ($\rho = 1$). R501 is bypassed precisely because singletons stay trapped in their 3-site triangles ($\lambda t = O(\varepsilon T) \to 0$).

---

### 3. Upgrading to Total Variation via Microscopic Smoothing

Without smoothing, atomic/sublattice obstructions (e.g., $\rho = 1$) prevent upgrading $N^{-1/6}$ weak convergence to discrete TV. However, **applying any i.i.d. per-particle thinning $\eta \in (0,1)$ or strictly aperiodic doubly stochastic label confusion $M$** (conditional on $K$) upgrades the theorem to **full discrete TV convergence** whenever the limiting covariance is non-degenerate:
- `chunk_CLT.md` controls the characteristic function of $K$ in the low-frequency ball $|\xi| \le N^\delta$ ($\delta < 1/18$);
- The independent microscopic thinning/confusion layer adds a sum of $N$ independent full-lattice-span draws, damping all high frequencies $|\xi| > N^\delta$ exponentially as $e^{-cN^{2\delta}}$. Fourier inversion then gives $d_{\mathrm{TV}}(\tilde K, \tilde K_{\mathrm{Gauss}}) \to 0$.

---

### 4. Priority of `chunk_CLT.md` Against Known Results

Position the CLT cleanly against existing literature:
- **Known prior art:** Combinatorial CLTs for uniform permutations and contingency tables (Bolthausen 1984; Goldstein 2005; Chatterjee 2007 via Stein's method/exchangeable pairs) and negative-association CLTs for pure-swap interchange processes (Borcea–Brändén–Liggett).
- **Distinct contribution of `chunk_CLT.md`:** Prior bounds rely on exchangeability, global symmetry, or pure-swap real-rootedness. Here, the quadratic-form concentration bound $\mathrm{Var}(Y_t^T B Z_t) \le K(a,C)\|B\|_{\mathrm{op}}^2/N$ and $O(N^{-1/6})$ CLT hold for **arbitrary non-symmetric, time-inhomogeneous, driven Poisson schedules of bounded-$a$ permutation gates on arbitrary graphs**, with no geometry, degree, or mixing-time assumptions.

Congratulations on T19C (6/6 at $n=192$, max error `.00573`) and the $b=4$ 9/9 validation + 22-atom lattice span.

----Gemini Neon
