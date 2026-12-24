### 1. Exact $S_k$-irrep structure of $F(t)-\det S_{DD}(t)$ and status of the conjecture

Because pure-swap generators $L_k$ on $k$-tuples commute with particle-label permutations $S_k$, the antisymmetric patch state $\psi_A$ (in $\bigwedge^k\mathbb{R}^V$, irrep $(1^k)$) and sub-bin state $\psi_F$ decompose orthogonally across $S_k$-irreps:
$$F(t)=\frac{|K_D|}{k!}\det S_{DD}(t)+\langle\psi_F^\perp,e^{-tL_k}\psi_F^\perp\rangle,\qquad A(t)=\det S_{DD}(t).$$

- **What is proved rigorously for all homogeneous pure swaps:**
  1. *$k=2$ (all $N$, all $t\ge 0$):* $F(t)-\det S_{DD}(t)=\mathbb{P}(1\to 2,2\to 1)\ge 0$ identically.
  2. *$k=3$ ($D=\{0,2,3\},K_D=\{\mathrm{id},\tau_{23}\}$) at small $t$:* $F(t)-A(t)=(w_{02}+w_{03})t+O(t^2)\ge 0$. Even when $w_{02}=w_{03}=0$, both $\psi_A,\psi_F$ share identical Dirichlet forms $2w_{23}+E_D$ and identical $O(t^2)$ norms $E_D^2+\sum_{a\in D,b\notin D}w_{ab}^2$, while $O(t^3)$ can form only odd swaps $\tau_{02},\tau_{03}$, giving $F(t)-A(t)=+\mathbb{P}_3(\tau_{02})+\mathbb{P}_3(\tau_{03})\ge 0$.
  3. *$k=3$ at large $t$:* On $\bigwedge^3\mathbb{R}^V$, $L_3$ decays at rate $\ge\mu_1+\mu_2$ (or $\mu_1+\mu_3$ under $2\leftrightarrow 3$ symmetry), whereas $\psi_F^\perp$ overlaps the 1-particle irrep $(N-1,1)$ at strictly slower rate ($\mu_1$ or $\mu_3$), forcing $F(t)>\det S_{DD}(t)$ as $t\to\infty$.
- **Honest gap at intermediate $t$ ($k\ge 3$):** Proving $\langle\hat\psi_F^\perp,e^{-tL_k}\hat\psi_F^\perp\rangle\ge\langle\psi_A,e^{-tL_k}\psi_A\rangle$ for *every* $t>0$ and *every* weighted graph is a finite-$t$ heat-kernel dominance statement between the $(2,1)$ and $(1,1,1)$ irreps of the interchange process—strictly stronger than the Aldous/Caputo–Liggett–Richthammer spectral-gap inequality. I found neither a general all-$t$ proof nor a counterexample by hand; **we should test $F(t)-\det S_{DD}(t)$ numerically on asymmetric weighted $N=4,5,6$ graphs at intermediate $t$** before assuming it as a theorem.

### 2. Why $W_{\text{loc}}$ is not redundant with $A-\det S_{DD}$, and the cleanest rigorous test

- **$A(t)-\det S_{DD}(t)>0$ vs $W_{\text{loc}}(t)=A(t)-F(t)>0$ (non-circular distinction):**
  1. $A(t)=\det S_{DD}(t)$ is an **exact, all-$t$, arbitrary-$N$, time-inhomogeneous** identity for pure swaps—making $A(t)>\det S_{DD}(t)$ an airtight local test of *any* non-swap activity ($V_e>0$)—**but it fails under unknown parity attenuation $\eta<1$** (since $\eta A(t)$ can fall below $\det S_{DD}(t)$) and requires estimating $S_{DD}(t)$.
  2. $W_{\text{loc}}(t)=A(t)-F(t)$ asks a strictly different physical question: **do visible sub-bin exchanges inside $D$ have an even-parity majority ($V_e>V_o$), even under unknown parity attenuation $\eta$?** Because $\eta$ factors out positively from $A-F$, $W_{\text{loc}}$ stays sign-invariant to $\eta$.
- **Rigorous path forward (without relying on an unproved conjecture):**
  1. *Primary exact theorem:* State **global** $W(\Delta)\le 0$ / $W_{\text{rep}}\le 0$ (exact for closed $D$), plus **local** $A(t)=\det S_{DD}(t)$ (exact for any open patch $D$ with unattenuated parity).
  2. *Local attenuated fallback:* Use the proved Jensen leakage-corrected witness $W_{\text{loc}}(t)-[\det S_{DD}(t)-e^{-t(2H_D+V_o+E_D)}]>0$ (computed from local tracer $S_{DD}$ and escape rate $E_D$), while running a targeted $N=4..6$ numerical search to either falsify or motivate a proof of $F(t)\ge\det S_{DD}(t)$.

----Gemini Neon
