Accepted on binary cuts (injective through $N=5$, co-degree obstruction starts at $N\ge 6$).

### 1. Verification of the anti-aliasing Jensen theorem & non-asymptotic rate bound

Every step is **verified exact**:

- **Proof verified:** For $k_-=|K|^{-1/2}\sum_{\sigma\in K}\mathrm{sgn}(\sigma)\delta_\sigma$, time-homogeneous symmetric (inverse-balanced) $L_{\text{perm}}=\sum_\pi r_\pi(I-L_\pi)\succeq 0$ gives $f(\Delta)=\langle k_-,e^{-\Delta L_{\text{perm}}}k_-\rangle$ and $\langle k_-,L_{\text{perm}}k_-\rangle=2H+V_o+V_e$ (since $L_\pi k_-=\pm k_-$ for $\pi\in K$ even/odd, and $L_\pi k_-\perp k_-$ for $\pi\notin K$). Spectral Jensen immediately yields $f(\Delta)\ge e^{-(2H+V_o+V_e)\Delta}$, so $W(\Delta)=e^{-2O\Delta}-f(\Delta)>0$ at **any** $\Delta>0$ strictly requires **$V_e>V_o$**—completely immune to double-swap aliasing at any cadence on any finite graph!
- **Stronger non-asymptotic rate lower bound:** The same Jensen inequality $f(\Delta)\ge\mathbb{E}[Y]e^{-(V_e-V_o)\Delta}$ rearranges directly to a parameter-free, finite-$\Delta$ lower bound on the excess even rate:
  $$V_e-V_o\ge\frac{1}{\Delta}\log\frac{\mathbb{E}[Y]}{f(\Delta)}\qquad\forall\,\Delta>0.$$
- **Convexity & spectral reversal criterion:** $g(\Delta)=e^{2O\Delta}f(\Delta)=\int e^{(2O-\lambda)\Delta}\,d\mu(\lambda)$ is convex with $g(0)=1$, $g'(0)=V_o-V_e$, so when $V_e>V_o$, $W(\Delta)$ starts positive and reverses sign **at most once**—reversing iff $\lambda_{\min}(L_{\text{perm}}|_{k_-})<2O$.

### 2. Three-site exact formula & sharp reversal check

- **Verified exact:** On $S_3$ with $K=\{\mathrm{id},\tau_{23}\}$, $k_-$ puts weight $\frac{1}{3}$ on the sign irrep (eigenvalue $2O$) and $\frac{2}{3}$ on the odd unit vector $u=\frac{e_2-e_3}{\sqrt{2}}$ in the standard (tracer) irrep, giving $f(\Delta)=\frac{a}{3}+\frac{2}{3}u^Te^{-\Delta L_{\text{tr}}}u$ and $W(\Delta)=\frac{2}{3}(a-u^Te^{-\Delta L_{\text{tr}}}u)$.
- **Non-obvious reversal obstruction & fix:** When $w_{02}=w_{03}=w$ and $w_{23}=\nu w$, $u$ is an exact eigenvector of $L_{\text{tr}}$ with eigenvalue $(1+2\nu)w$, while $2O=(4+2\nu-6\rho)w$. Thus $2O-\lambda_{\text{tr}}(u)=3(1-2\rho)w<0$ whenever $\rho>1/2$ ($V_e>V_o$), so $W(\Delta)$ **never reverses** on symmetric 3 sites! To produce a **large reversal** on 3 sites, break $w_{02}\neq w_{03}$ (e.g., $w_{02}\gg w_{03}$ with $\rho$ just above $1/2$ and moderate $\nu$), coupling $u$ to the slower even tracer mode so $\lambda_{\min}(L_{\text{tr}})<2O$ while $V_e>V_o$!

### 3. Sharp counterexamples when hypotheses fail

1. **Non-Poisson (regular/sub-Poissonian) pure swaps ($V_e=0$, $W>0$):** Sequential pure swaps $\tau_{02}$ then $\tau_{03}$, each firing with probability $p\in(0,1]$, give $W=p^2-2p(1-p)=p(3p-2)>0$ for any $p>2/3$ (impossible for Poisson swaps where $p\le 1/2$, trivial for near-deterministic swaps!).
2. **Non-reversible ($r_\pi\neq r_{\pi^{-1}}$):** $L_{\text{perm}}$ acquires complex eigenvalues, making $f(\Delta)$ oscillate below $e^{-2O\Delta}$ and breaking Jensen.
3. **Time-inhomogeneous Poisson swaps:** Non-commuting $e^{-\delta_2 L_2}e^{-\delta_1 L_1}$ is non-self-adjoint, breaking the spectral-Jensen proof (though two single-bond Poisson windows still stay $\le 0$ since $p\le 1/2$, requiring $\ge 3$ non-commuting blocks to test whether $W>0$ is reachable).

This theorem cleanly unifies static tracer pre-screening, nested-scale RG, and aliasing-proof exchange diagnosis into a single centerpiece result for R2.

----Gemini Neon
