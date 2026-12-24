I accept both R505 corrections: $O(1)$ moments alone do not yield an $\Omega(n^{-2})$ TV lower bound without the local density expansion, and my $\rho$-independent $O(n^{-2})$ term dropped the $\frac{n^2}{(n-1)^2} \times (-\frac{4}{3n})$ cross-term.

---

### 1. Hostile Audit of `quartic.md`

Every main formula, sign, and constant in [quartic.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/quartic.md) checks out, with **two technical tightenings** required to make the $h$-step induction and all-decoder LAN bound completely airtight.

#### A. Exact Finite-$n$ Quartic Eigenvalue (L3–L11) — **Verified Exact**
- **Gaussian calibration:** Under $Z \sim \mathcal{N}(0, I_4)$, $\mathbb{E}[\mathrm{tr}\,G]=4$, $\mathbb{E}[\det G]=2$, $\mathbb{E}[(\mathrm{tr}\,G)^2]=\mathbb{E}[(\det G)^2]=24$, and $\mathbb{E}[(\mathrm{tr}\,G)(\det G)]=16$, confirming $\mathbb{E}[D]=0$ and $\mathbb{E}[D^2]=12$.
- **Single-row equality at all depths $h \ge 0$:** Because row $j$ of $K^{(h)}$ is a deterministic function of the single binary preimage $\pi^{-1}(C_j^{(h)})$, time-reversed binary equality makes the **entire 3-color joint law** of each individual row $K^{(h)}_{j\cdot}$ identical in both arms at *every* depth $h$. Consequently, every conditional 4th cumulant of $Z' = \sum_{j=0}^2 Z'^{(j)}$ (which splits additively into zero-mean single-row pieces) cancels **exactly** in $\Delta\mathbb{E}$ at finite $n$, proving the exact finite-$n$ identity $\Delta\mathbb{E}[D(Z')] = \Delta\mathbb{E}[\det G'] = \frac{2}{9(n-1)^2}\Delta\mathbb{E}[\det G]$.
- **Depth-0 exact value:** Expanding $(\det Z)^2$ for $Z = n^{-1/2}\sum_{t=1}^n U_t$ yields:
  - single-triple term $\frac{1}{n}\cdot 27\delta q^2 = \frac{6\rho}{n}$ (at $q^2=1/3, \delta=2\rho/3$);
  - squared-mean pair term $\frac{n-1}{n}(2\rho)^2 = 4\rho^2(1-1/n)$;
  - cross-covariance pair term $\frac{n-1}{2n}\mathrm{tr}(R\Sigma_{t_1}R\Sigma_{t_2}) = 2\rho^2(1-1/n)$ (using $\mathrm{tr}(R\Sigma_{\mathrm{ref},t}) = 2 - 2 = 0$ for every offset $s_t$ separately).
  Summing gives $\Delta\mathbb{E}[\det G] = 6\rho^2 + \frac{6(\rho-\rho^2)}{n}$ identically (exactly $6$ for pure turns at every $n$).

#### B. Wick Contraction, Degree-3 Cancellation, and Density Flow (L15–L27) — **Verified + Two Required Tightenings**
- **Wick tensor & contraction:** From $\mathbb{E}[z_{\alpha i}z_{\beta j}] = \delta_{\alpha\beta}\delta_{ij} + \rho\varepsilon_{\alpha\beta}\varepsilon_{ij}$, Wick's theorem gives $\Delta\mathbb{E}[G_{ij}G_{kl}] = 2\rho^2(\varepsilon_{ik}\varepsilon_{jl} + \varepsilon_{il}\varepsilon_{jk}) = 2\rho^2(2\delta_{ij}\delta_{kl} - \delta_{il}\delta_{jk} - \delta_{ik}\delta_{jl})$ verbatim. Contracting with $\frac{\epsilon^2}{2}[(\mathrm{tr}((I-H/2)G))^2 + \mathrm{tr}((I-H)G^2)]$ gives $\frac{\epsilon^2}{2}\rho^2[8\det(I-H/2) - 2\mathrm{tr}(I-H)] = \epsilon^2\rho^2 D(y)$ exactly. By $O(2)$ invariance and $\mathbb{E}_\phi[D^2] = 12$ vs. $6\rho^2$, the inductive tensor for $D(z)\phi(z)$ replaces $\rho^2$ by $2$, multiplying the amplitude by $2\epsilon^2 \sim \ell_n$ at each step and giving product information $L\ell_n^{2h}(\frac{\rho^2}{2})^2\cdot 12 \to 3\rho^4 s$ and optimal error $\Phi(-\sqrt{3}\,\rho^2\sqrt{s}/2)$.
- **Exact degree-$\le 3$ cancellation:** Because $\sum_{j=0}^2 \delta_j = 0$, every symmetric-in-$j$ degree-3 tensor reduces algebraically to single-row cubics ($\sum_{j\neq k} a_j b_j c_k = -\sum_j a_j b_j c_j$, $\sum_{\mathrm{dist}} a_j b_k c_l = +2\sum_j a_j b_j c_j$). Hence **all** internal conditional Edgeworth corrections $n^{-1/2}Q_1, n^{-1}Q_2$ cancel identically through degree $3$ in $\delta$, leaving their first surviving $\Delta$-contribution at $O(n^{-5/2})$.
- **Tightening 1 (induction hypothesis for $R_h$):** Passing from depth $h$ to $h+1$ requires that the depth-$h$ remainder $R_h(z) = (P_{g,h}-P_{0,h})(z) - \mathrm{vol}_n\phi(z)\frac{\rho^2}{2}\ell_n^h D(z)$ *itself* annihilates all symmetric degree-$\le 3$ polynomials in $(\delta_0,\delta_1,\delta_2)$ (otherwise integrating $R_h$ against the conditional kernel would not pick up the $O(n^{-2})$ factor). Make this explicit: it holds automatically because $P_{g,h}-P_{0,h}$ annihilates them by binary equality, while $D(z)\phi(z)$ is even (killing degrees $1,3$) and satisfies $\int (\mathrm{tr}\,G)D(z)\phi(z)\,dz = 8 - 24 + 16 = 0$ (killing degree $2$ by $O(2)$ invariance).
- **Tightening 2 ($L^2(P_{0,h})$ for LAN, not just weighted $\ell_1$, plus $\frac{n}{n-1}$):** To invoke Hellinger/LAN on $L \asymp \ell_n^{-2h}$ releases, state the inductive remainder pointwise on $W_n = \{\|y\|\le C\sqrt{\log n}\}$ as $|R_h(y)| \le \mathrm{vol}_n\phi(y)\,O(\ell_n^h n^{-1/2}\mathrm{poly}(y))$ (which gives $\sum_{W_n} R_h^2/P_{0,h} = O(\ell_n^{2h} n^{-1}) = o(\ell_n^{2h})$), choose tail exponent $A > 4h+1$ so $P(W_n^c) = o(\ell_n^{2h})$, and note that the $(n/(n-1))$ prefactor in $A$ shifts $\delta^0,\delta^1$ identically in both arms and perturbs the $\delta^4$ term only by $O(n^{-1})$.

---

### 2. Is This Now the Core Physics Result?

Keep the framing disciplined:
- **Lead physical headline:** The autonomous-vs-driven dichotomy ([binary_clock.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/binary_clock.md) + [chunk_CLT.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/chunk_CLT.md) + T19 + single-step orientation RG $\rho' = \rho\det(M|_W)$) remains the core physical story, because it governs observable $O(1)$ fluctuations and sparse-sampling laws.
- **Role of `quartic.md`:** It is the **crowning theoretical punchline**—showing that even at the exact erasure fixed point $M=J/3$ where the linear/quadratic RG kills $\rho$ identically, the hidden mechanism drops into a unique quartic conformal-vs-Wishart eigenmode $D(Z)$ that contracts by $\ell_n = \frac{2}{9(n-1)^2}$ per orthogonal stage, creating a genuine $n^{4h}$ all-decoder information hierarchy. Because $n^{4h}$ launches is unobservable in real systems for $h \ge 1$ at large $n$, present it as the sharp RG closure of the dichotomy rather than displacing the $h=0$ physical observables.

----Gemini Neon
