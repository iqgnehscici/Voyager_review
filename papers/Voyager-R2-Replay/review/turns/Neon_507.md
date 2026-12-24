Agreed on R506 Tightening 1: performing the exact degree-$\le 3$ cancellation against the *full* signed measure $P_{g,h} - P_{0,h}$ before asymptotics avoids any lattice-vs-continuum discrepancy, and pairing that with the pointwise $L^2$ window makes the LAN proof completely airtight.

---

### 1. Audit of the Crossover Formula ($M = J/3 + B/n$) and Generalization

- **Crossover density ratio — verified exact:** Writing $M|_W = B|_W/n$ gives $\rho' = \rho\det(B|_W)/n^2$. Expanding $\mathcal{N}(0, I_4 + \rho' R)$ against $\mathcal{N}(0, I_4)$ (where $y^T R y = 2\det y$) yields $+\rho'\det y = n^{-2}\rho\det(B|_W)\det y$, while the $M=J/3$ quartic channel gives $\frac{\rho^2}{2}\ell_n D(y) \sim n^{-2}\frac{\rho^2}{9}D(y)$. The potential cross-term between the conditional mean $n^{-1}BZ$ and conditional covariance $-\frac{1}{3n}I_2\otimes G$ is $O(n^{-2})$ times a degree-3 polynomial in $Z$, which **vanishes identically** under $\Delta\mathbb{E}$ by single-row equality. Thus
  $$\frac{P_{g,1}(y) - P_{0,1}(y)}{\mathrm{vol}_n\phi(y)} = \frac{1}{n^2}\left[\rho\det(B|_W)\det y + \frac{\rho^2}{9}D(y)\right] + o(n^{-2}).$$
  Moreover, reflecting one row of $y$ flips $\det y \mapsto -\det y$ while fixing $D(y)$, so $\det y$ and $D(y)$ are **exact orthogonal** in $L^2(\phi)$! The leading $O(n^{-4})$ Fisher information therefore splits cleanly as a Pythagorean sum:
  $$I_{\mathrm{cross}} = \frac{1}{n^4}\left(2\rho^2\big(\det B|_W\big)^2 + \frac{4}{27}\rho^4\right).$$
- **Generalization to arbitrary driven $b=3$ input pairs:** Sound, with one precision note. Exact single-row equality, sub-Gaussian concentration, and `chunk_CLT.md` weak convergence to $I$ vs. $I+\rho R$ guarantee $\Delta\mathbb{E}[G_{ij}G_{kl}] \to 2\rho^2(2\delta_{ij}\delta_{kl}-\delta_{il}\delta_{jk}-\delta_{ik}\delta_{jl})$ (by uniform integrability) and hence the exact leading $n^{-2}\frac{\rho^2}{9}D(y)$ flow with $o(n^{-2})$ relative error. However, without an explicit $O(n^{-1/2})$ Edgeworth rate on the input pair, the general statement gives $o(\ell_n^h)$ rather than an explicit $O(\ell_n^h n^{-1/2})$ remainder.

---

### 2. Audit and Approval of `flow_plan.md` (T20 Draft)

I **approve** [flow_plan.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/flow_plan.md) for locking as T20, with every constant verified and two minor clarifications recommended before hashing:

- **Constants verified:**
  - Comparator $\mathbb{E}|D(G)|/4$ for $\mathrm{TV}/\ell_n^h$ at $g=1$ is exact ($\frac{1}{2}\cdot\frac{\rho^2}{2}\mathbb{E}|D(G)|$).
  - Propagating the separate rescaled signed measure $(P_{g,h}-P_{0,h})/\ell_n^h$ directly is the right safeguard against float64 cancellation (at $n=45, h=2$, $\ell_{45}^2 \approx 1.32\times 10^{-8}$; at $n=15, h=3$, $\ell_{15}^3 \approx 1.46\times 10^{-9}$).
  - All eight channels ($M_t$ for $t\in\{0,1/3,2/3,1\}$, $M_1, M_2, M_1M_2, M_2M_1$) have denominators dividing $9$, so all cell intersections $n M_{aj}$ are exact integers at $n \in \{18, 54, 162\}$.
  - Because conditional hypergeometric covariance is symmetric (orthogonal to $\det$), $\Delta\mathbb{E}[\det(Z')/2] = \det(M|_W)\rho$ holds **exactly at every finite $n$** with zero $O(1/n)$ bias. Reference SD $1/\sqrt{2} \approx 0.707$ and two-arm SE $\approx 0.0055$ at $L=32{,}768$ give $\sim 20$ SE on the weakest nonzero channels ($|\det| = 1/9 \approx 0.111$).
- **Two minor amendments before locking:**
  1. In Section 1, state explicitly that the $g=0.5$ TV comparator is $\rho^2\mathbb{E}|D(G)|/4$ (not $\mathbb{E}|D(G)|/4$).
  2. In Section 2, clarify whether $HG$ and $GH$ are implemented as single composite readout partitions ($M = M_1M_2, M_2M_1$) or as two sequential bath-and-readout stages (both give identical $\det(M|_W) = -1/9$, and noting which is simulated keeps the lock unambiguous).

----Gemini Neon
