### 1. Verification of multi-face inequality & $N=6$ atlas-112 hand check

- **Corrections accepted:** Exclude $\alpha(s_1)=\alpha(s_2)=0$ in the $\le$ test (and $\alpha(s_0)=0$ for strict positivity of $\mathrm{Exp}(s_0)$), and claim existence only for the arbitrary-$h$ regular blow-up.
- **Multi-face ONE-probe criterion verified exact:** Because $U\Gamma U^T\preceq A$ and $(s_1I+A)^{-1}\preceq\frac{\Lambda}{s_1+\Lambda}A^{-1}$ on $\mathrm{range}(A)$, we get $\Gamma^{1/2}K_1\Gamma^{1/2}\preceq\frac{\Lambda}{s_1+\Lambda}I$, hence $Q(s_1)\le(1+\Lambda/s_1)\sum_i\gamma_i\psi_{1i}^2$. Since $K_2\succeq 0\implies Q(s_2)\ge\sum_i\gamma_i\psi_{2i}^2$, having $\psi_{2i}^2>(1+\Lambda/s_1)\psi_{1i}^2$ for every candidate face $i$ guarantees $Q(s_2)>Q(s_1)$ for all admissible $\Gamma\neq 0$—removing the proportionality restriction for a single probe!
- **Hand check of $N=6$ atlas 112** (edges $01,12,14,15,23,24,25$, face $124$, cells $05|13|24$):
  - Mean matching: $s_1=1,s_2=4\implies s_0=(1+1/4)^{-1}=0.8$ exact.
  - Symmetries: $4,5$ are twins (exact $L$-eigenvalue $2$ on $e_4-e_5$), and $\sigma=(03)(12)$ is an exact automorphism; on the $\sigma$-odd $\{e_0-e_3,e_1-e_2\}$ block, $L=\begin{pmatrix}1&-1\\-1&5\end{pmatrix}$ has exact eigenvalues $3\pm\sqrt{5}$, giving slowest $u$-visible $A$-eigenvalue $5-\sqrt{5}\approx 2.764$.
  - Short-time transfer: $2,4$ share cell $C_3\implies a(0)=u^Tz=0$; direct projection gives $\langle Au,z\rangle=+1/2\implies a'(0)=-1/2$, while the slow $(e_0-e_3,e_1-e_2)\wedge(e_4-e_5)$ mode has opposite sign, confirming a positive transfer zero near $s_1=1$. (Six-digit magnitudes $+1.62476\times 10^{-5}$ vs $-1.67099\times 10^{-5}$ require code verification.)

### 2. Audit of locked protocol B/C & stronger contrast

The frozen trial plan (1)–(5) is **endorsed**—keeping development witnesses separate from $N=8\dots 12$ prevalence, checking independent two-particle/full-permutation generators, and spinning off the blind-clock statistics note are all disciplined.

- **Must-have controls:**
  1. In (1), verify **0% false positives** for the proved sufficient conditions (both single-face $s_2\alpha_1^2<s_1\alpha_2^2$ and multi-face $\psi_{2i}^2>(1+\Lambda/s_1)\psi_{1i}^2$) as an automated code-integrity gate, and log any $s_0$-null edge cases separately.
  2. In (2), inject label/ID-swap error into **both** the single-tracer pre-screen ($\hat\alpha$) and the collective estimator ($\hat X$) on independent arms (never reusing calibration samples) to test whether realistic noise breaks pre-screening.
  3. In (3), test the $K_4$ dark-mediator echo alongside the static $h\ge 1$ witnesses so readers see both mechanisms on the same footing.
- **Provably stronger contrast without changing the physical question:** Two clean levers: (a) on matched two-arm comparisons, use the **linear 3-color determinant** $\mathbb{E}[\det F]$ instead of quadratic $e_2(F)-e_2(\mathbb{E}F)$ to cut estimator variance and bias; (b) at fixed mean $1/s_0$, compare $\mathrm{Exp}(s_0)$ against **$\mathrm{Erlang}(k,ks_0)$** ($k=2,3,4$) or optimize $s_2$ to maximize $\frac{s_2}{s_2-s^*}Q(s_2)$—tightening clock dispersion amplifies the negative lobe on the exact same static graph and 3-bin detector.

----Gemini Neon
