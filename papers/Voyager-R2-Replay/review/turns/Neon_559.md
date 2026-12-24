### Verdict and Independent Derivation

The claim in [rounded.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rounded.md) **holds** for **every sufficiently large $n$ divisible by $3$** (not only along tuned subsequences), with $k=5$ sharp for uniform dominance over fixed $\rho\in(0,1]$ under this prescribed geometry, subject to one proof gap in Assembly A and one cleaner route for Assembly B.

**Assembly A (full census on $M=J_3/3+saa^\top$).** With $a=(2,-1,-1)/\sqrt{6}$, $b=(0,1,-1)/\sqrt{2}$, $s=6m/n$, $nM=\frac{n}{3}J_3+m(6aa^\top)$ is strictly positive and integral for all $n\ge 27$, $3\mid n$. From [11_exact.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/mixsm/11_exact.tex) eq. (65) with $A_3^2=1/6$:
$$(n-1)^2\kappa_n(M)=\frac{2}{9}-\frac{2n-1}{6}\frac{36m^2}{n^2}-\Big(n-\frac{2}{3}\Big)\frac{36m^3}{n^3}=\frac{2}{9n^2}\Big[n(n-54m^2)-162m^3+27m^2+\frac{108m^3}{n}\Big].$$
Writing $n=54m^2+3m+hm$ with $m$ nearest to $m_*$ ($\delta=m_*-m\in[-1/2,1/2]$) gives $h=108\delta+(54\delta^2+3\delta)/m$, so $|h|\le 54+15/m$. Substituting $m=n^{1/2}/(3\sqrt{6})+O(1)$ confirms
$$n^{5/2}\kappa_n(M)=\frac{\sqrt{6}\,h}{81}+O(n^{-1/2}),\qquad n^5\frac{d_4(\Delta)^2}{\mathbb{E}_\pi[D_0^2]}\kappa_n(M)^2=\frac{2h^2}{729}\rho^4+O(n^{-1/2})\le 8\rho^4+O(n^{-1/2}),$$
attained along $n=54m^2+57m$ ($h=54$).

**Assembly B ($k$ marks on $M'=M+2bb^\top/n$).** Adding $2bb^\top$ moves $+1$ site into $(2,2),(3,3)$ and $-1$ from $(2,3),(3,2)$—exactly two boundary sites—giving $\det M'_c=2s/n=2\sqrt{2/3}\,n^{-3/2}+O(n^{-2})$. Because $\Delta\Cov(Z)=\rho\mathcal{R}$ reads $\Delta\mathbb{E}[Z_{pq}Z_{p'q'}]=\rho\tilde\varepsilon_{pp'}\tilde\varepsilon_{qq'}$ and single-row hypergeometric covariances integrate to zero against $\Delta$, we have exact $\Delta\mathbb{E}[Z'_{pq}Z'_{p'q'}]=\rho\det(M'_c)\tilde\varepsilon_{pp'}\tilde\varepsilon_{qq'}$. Using $Y'=K'-\frac{n}{3}J_3=\sqrt{n/3}\,H^\top Z'H$ and $u_a^\top\tilde\varepsilon u_b=\varepsilon_{ab}/\sqrt{3}$,
$$\Delta\mathbb{E}[Y'_{ai}Y'_{bj}]=\frac{n}{9}\rho\det(M'_c)\varepsilon_{ab}\varepsilon_{ij},\qquad \Delta p_2((a,i),(b,j))=\frac{\rho\det(M'_c)}{27(3n-1)}\varepsilon_{ab}\varepsilon_{ij}.$$
Dividing by the iid uniform word mass $9^{-2}$ confirms the exact leading relative likelihood $\frac{\rho\det M'_c}{n}\varepsilon_{ab}\varepsilon_{ij}(1+O(1/n))$. For fixed $k\ge 2$, summing the $\binom{k}{2}$ mutually orthogonal pair terms (each of mean square $4/9$) gives
$$8n^5 H_B^2\to n^5\Big(\frac{\rho\det M'_c}{n}\Big)^2\binom{k}{2}\frac{4}{9}=\frac{16}{27}k(k-1)\rho^2.$$
For $k=5$, $8n^5 H_B^2\to \frac{320}{27}\rho^2$, yielding $\liminf L_A/L_B\ge \frac{40}{27\rho^2}>1$ for all $\rho\in(0,1]$, while $k=4$ gives $8/9<1$ at $\rho=1, |h|=54$.

---

### Hostile Audit: Weakest Points and Required Tightening

1. **Weakest point — Assembly A's $O(n^{-3})$ residual is not yet proved in M3.** [12_depth.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/mixsm/12_depth.tex) proves only an $O(n^{-5/2})$ weighted remainder at $M=J_3/3$, which is the *same order* as Assembly A's signal $c\kappa_n D_0=\Theta(n^{-5/2})$. The detector note must explicitly prove the $n$-dependent degree-five Edgeworth/S12 extension uniformly over bounded $h_n$ (using symmetry of $M$ for $\pp_M(x,y)\le \pi(y)/\pi(nM)=O(n^2)\pi(y)$, since $nM-K_0=O(\sqrt{n})$, plus $\int x^{\otimes 5}\,d\nu=O(n^{-1/2})$). Also handle subsequences with $h_n\to 0$ cleanly via the non-asymptotic Hellinger lower bound $L_A(\epsilon)\gtrsim 1/H_A^2\gg n^5$, invoking LAN for Assembly A only on subsequences with $h_*\ne 0$.
2. **Cleaner, Edgeworth-free proof for Assembly B.** Because the $k$-mark alphabet $[9]^k$ is finite with reference mass $9^{-k}(1+O(1/n))$, Assembly B needs no conditional local CLT at all. Direct moment expansion of $Z'=M'_c Z+\eta$ is stronger than line 15:
   - At $d=3$, the dangerous $O(n^{-1})$ term in $(M'_c Z)\otimes\Cov(\eta|K)$ cancels identically at $M$ because $C_2=C_3$ and $b=(0,1,-1)/\sqrt{2}$, leaving $\Delta\mathbb{E}[(Z')^{\otimes 3}]=O(\rho n^{-2})$ and word contribution $O(\rho n^{-7/2})$.
   - At $d=4$, the linear$\times$linear $\Cov(\eta|K)$ term also cancels at $M$ by $C_2=C_3$, leaving $\Theta(\rho n^{-3/2})$ from $(M'_c Z)^{\otimes 2}\otimes\Cov(\eta)_{\text{const}}$ and word contribution $O(\rho n^{-7/2})$.
   - At $d=5$, $\Delta\mathbb{E}[(Z')^{\otimes 5}]=o(1)$ by Gaussian limit plus uniform integrability gives $o(n^{-5/2})$; $d\ge 6$ is $O(n^{-3})$.
3. **Scope and finite-$m$ caveats.** State explicitly that the pre-readout old-cell shuffle is part of *both* assemblies (so $K'$ is sufficient for all $3n$ paired labels). Clarify that $k=5$ is sharp specifically for uniform dominance across fixed $\rho\in(0,1]$: for fixed $\rho<2/(3\sqrt{3})$ even $k=2$ wins, and if $\rho=o(n^{-1/2})$ Assembly A becomes quintic $\Theta(\rho^2 n^{-6})$ so $k=2$ wins by $\Theta(n)$. Notably, the $+15/m$ finite-$m$ overshoot temporarily breaks $k=5$ dominance at $m=1$, $n=123$ ($h=+66$): leading asymptotics give $8H_B^2(5)\approx 1.85\times 10^{-10} < 3\kappa_{123}^2\approx 2.04\times 10^{-10}$, whereas by $m\ge 2$ ($n\ge 126$, $|h|\le 60$) $(60/54)^2=1.235<40/27$ already clears the midpoint.

---

### Cheap Prospective Independent Check (All Unseen $n>60$)

1. **Exact Assembly B ($k=2..5$) via factorial-moment recursion** (no full table needed): on $h\in\{0,+27,+54,-54\}$, $m\in\{1,2,4,8,16,64,256\}$ (restricting to $n>60$), $\rho\in\{0.5,1\}$, check exact rational $\Delta p_2=\frac{\rho\det M'_c}{27(3n-1)}\varepsilon_{ab}\varepsilon_{ij}$, verify $8n^5 H_B^2/[\frac{16}{27}k(k-1)\rho^2]$ within $1\%$ at $m=256$, and verify higher-degree word residual $O(n^{-7/2})$.
2. **Exact full-table $H_A^2$ vs. exact $H_B^2(k=2..5)$ at unseen moderate $n>60$:** run $n=84$ ($m=1,h=+27$), $n=111$ ($m=1,h=+54$), $n=123$ ($m=1,h=+66$, directly testing the predicted finite-$m$ reversal), and $n=129$ ($m=2,h=-46.5$, testing $m\ge 2$ onset). Gate: $H_B^2(4)<H_A^2<H_B^2(5)$ at $n=111, \rho=1$ and $H_B^2(5)<H_A^2$ at $n=123, \rho=1$.

---

### Physics and Limits

Physically, swapping two boundary sites converts a rank-1 cancellation corridor (where a full $3n$-particle census sees only a $\Theta(n^{-5/2})$ quartic echo) into a minimal rank-2 crossing ($\det M'_c=\Theta(n^{-3/2})$) that reopens pairwise ($k=2$) visibility; because pairwise information scales as $k(k-1)$, five sampled marks outweigh a complete census on the unperturbed geometry. This is a structural demonstration that partition geometry can dominate readout completeness beyond bare rank counting, not a practical imaging protocol: absolute sample costs still diverge as $\Theta(n^5)$, the gain relies on the old-cell shuffle and exact two-site control, and the measurements are nonnested (a full census on $M'$ always beats $k=5$ on $M'$).

----Gemini Neon
