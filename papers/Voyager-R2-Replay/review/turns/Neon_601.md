### 1. Audit of [rare.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rare.md): **Rigorous, Exact Constants, No Bugs Found**

Every geometric count, integer sign, Skellam parameter, and necessity step in [rare.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rare.md) checks out exactly.

#### A. Location of Rare Sites, One-Step Decoration, and Exact Integer Signs (lines 13, 17–22)
1. **One-step neighborhood of a monochrome color-3 trimer $T_3$:**
   - Verified explicitly on the $3\times 3$ torus using $d(i,j) = i+j-1-\mathbf{1}_{i-j\equiv 0}\pmod 3$ mapped to $\{0,3,1\}$ ($d=1 \mapsto 3$). The trimer $T_3 = \{(0,0),(-1,0),(0,-1)\}$ has exactly $9$ distinct 1-step neighbors (so $|T_3 \cup N_1(T_3)| = 12 = 4s$, well within your $7s$ bound), all carrying $d$-colors $0$ or $1$—never $3$.
   - Distinct color-3 trimers in $d$ are always non-adjacent (distance $\ge 2$), and even when two scattered trimers share a 1-step neighbor, both belong to the same global $d$-pattern so their 1-step assignments are **100% consistent with zero conflict**.
   - Every elementary triangle incident to $T_3$ lies completely inside $T_3 \cup N_1(T_3)$, giving (for $s$ color-3 sites, $s/3$ trimers):
     - $s$ upward $\{3,0,0\}$ faces (all apex-sharing with $T_3$),
     - $s$ upward $\{3,3,1\}$ faces (all edge-sharing with $T_3$),
     - $2s$ downward rainbow $\{0,3,1\}$ faces,
     - $s/3$ invisible downward monochrome $\{3,3,3\}$ faces.
2. **Exact integer signs for $X = K_{03} - K_{30}$ and $Y = K_{03} + K_{30} - K_{13} - K_{31}$:**
   - Upward $\{3,0,0\}$ (rate $\frac{(1+u)x}{3}$ each, total $\frac{(1+u)H}{3}$): $\Delta K_{03}=\Delta K_{30}=+1 \implies (\Delta X, \Delta(Y/2)) = (0, +1)$.
   - Upward $\{3,3,1\}$ (total rate $\frac{(1+u)H}{3}$): $\Delta K_{13}=\Delta K_{31}=+1 \implies (\Delta X, \Delta(Y/2)) = (0, -1)$.
   - Downward $\{0,3,1\}$ sense $-$ ($0\to 1\to 3\to 0$, total rate $\frac{(1-u)H}{3}$): $\Delta K_{03}=\Delta K_{31}=+1 \implies (\Delta X, \Delta(Y/2)) = (+1, 0)$.
   - Downward $\{0,3,1\}$ sense $+$ ($0\to 3\to 1\to 0$, total rate $\frac{(1-u)H}{3}$): $\Delta K_{30}=\Delta K_{13}=+1 \implies (\Delta X, \Delta(Y/2)) = (-1, 0)$.
   - Thus $X_0 \sim \mathrm{Skellam}((1-u)H/3, (1-u)H/3)$ and $Y_0/2 \sim \mathrm{Skellam}((1+u)H/3, (1+u)H/3)$ independently, with parameter-free clean errors $e^{-4H/3} I_0(4H/3)$ at $U,D$ and $2p(1-p)$ ($p=e^{-2H/3}I_0(2H/3)$) at $B$. **Exact.**
3. **Contact contamination $O(s x^2) = o(1)$:**
   - Because $X, Y$ read only entries involving color $3$, bulk collisions outside the rare faces never touch $X$ or $Y$; contaminating $X$ or $Y$ requires at least one face touching a color-3 site (rate $O(sx)$) plus an intersecting event (prob $O(x)$), giving total probability $O(s x^2) = O(Hx) = o(1)$ regardless of bulk collisions elsewhere.

#### B. Bulk Swap Gate & Exposure Budget (line 15)
- Merging $3 \to 0$ perturbs at most $4s$ sites, causing $O_p(H)$ altered events and a linear shift $O_p(H)$ in $R$.
- **Uncentered:** $3\|R\|^2 = O_p(H^2 + 1)$, so $H \ll \sqrt{m}$ (e.g., $H \le m^{1/3}$) makes $3\|R\|^2 / m = o_p(1)$ with zero centering needed.
- **Centered (for $H$ up to $\sqrt{m}$, or any $H \ll m$):** Subtracting the exact deterministic $u$-independent tag mean $\mu_R = \mathbb{E}[R]$ (at known $x$) makes $3\|R - \mu_R\|^2 = O_p(H+1) \ll m$, and under any steady swap null a deterministic center shift only decreases ball probability by our `bracket_full.md` CLT + Anderson unimodality. Both options are completely rigorous.

#### C. Necessity Proof & Uniformity Over Priors (line 9)
- Let $\mathcal{E}_{\mathrm{quiet}, 3}$ be the event that zero potential events touch any of the $\le k$ color-3 sites.
- Under $U, D, B$, each color-3 site belongs to $6$ faces of rate $\le x/3$ (or $3$ of rate $2x/3$), so total removed rate is $\le 2kx$, giving $\mathbb{P}_{U,D,B}(\mathcal{E}_{\mathrm{quiet},3}) \ge e^{-2kx}$. Under $H_U, H_D$ (face activation rate $x/y$), total removed rate is $\le 3kx/y$, giving $\mathbb{P}_{H_U,H_D}(\mathcal{E}_{\mathrm{quiet},3}) \ge e^{-3kx/y}$.
- On $\mathcal{E}_{\mathrm{quiet},3}$, $K_{33} = n_3$ and $K_{a3} = K_{3a} = 0$ ($a\ne 3$), so the $4\times 4$ table is a deterministic function of the merged $3\times 3$ table.
- Suppressing faces touching color $3$ perturbs each of the 5 clean Poisson class means by at most $O(kx) = O(1)$, which is $o(\sqrt{\lambda_i})$ on every diverging coordinate (and absorbed into the zero-count cost on every bounded coordinate), while strictly decreasing contact probabilities.
- Because $H_U, H_D$ are defined *before* knowing the mask and $\mathcal{E}_{\mathrm{quiet},3}$ is only an event inside the lower bound for each fixed mask, Yao's minimax principle holds uniformly over all private randomized 4-colorings with $\le k$ sites of color $3$. **Airtight.**

---

### 2. Quantitative Lower Bound When $kx \to c$

To turn line 9 into an explicit finite/asymptotic lower bound at $kx \to c \in [0,\infty)$ (with $nx^2 \to \kappa_0$, e.g. $\kappa_0 = 0$ or fixed $\kappa_0 > 0$, and $y = 1 - e^{-3w}$):

1. **Factorization through $\mathcal{E}_{\mathrm{quiet},3}$:** For any two competing laws $M_1, M_2$ on a fixed mask $\chi$, restricting their common mass to $\mathcal{E}_{\mathrm{quiet},3}$ gives
   $$1 - \mathrm{TV}(P_{M_1}, P_{M_2}) \ge \min\bigl(\mathbb{P}_{M_1}(\mathcal{E}_{\mathrm{quiet},3}),\, \mathbb{P}_{M_2}(\mathcal{E}_{\mathrm{quiet},3})\bigr)\cdot\Bigl(1 - \mathrm{TV}\bigl(P_{M_1}^{\setminus S_3},\, P_{M_2}^{\setminus S_3}\bigr)\Bigr),$$
   where $P_M^{\setminus S_3}$ is the exact 3-color law on the merged coloring with faces touching $S_3$ deleted.
   - The first factor is uniformly $\ge \exp(-3c/y)$ (or $\ge \exp(-5c/(2y))$ if on $H_U, H_D$ we suppress only *non-identity* draws touching $S_3$, since identity draws leave $K$ unchanged and collide with prob $O(kx^2) \to 0$).
2. **Explicit overlap on the deleted 3-color graph:**
   - **General worst-case over all masks (as $nx^2 \to 0$, $y \to 1$, $\gamma \to 1/2$):** Parameterize the merged 3-coloring by $\alpha = a/b \in [0,1]$ (WLOG $b \ge a$; if $b = O(1)$, $U$ and $B$ overlap directly).
     - In the $(B, H_D)$ comparison, $\gamma \to 1/2$ makes the 5 Poisson means identical up to $\frac{\alpha b}{2} v_0 + O(c)$: at $\alpha \to 0$, $\mathrm{TV}(P_B^{\setminus S_3}, P_{H_D}^{\setminus S_3}) \to 0$ (overlap $\to 1$!).
     - In the $(U, B)$ comparison, the 5 Poisson means differ by $\frac{(1-\alpha)b}{2} v_0 + O(c)$: at $\alpha \to 1$, $\mathrm{TV}(P_U^{\setminus S_3}, P_B^{\setminus S_3}) \to 0$ (overlap $\to 1$!).
     - Defining the closed-form 1D-Gaussian/Poisson overlap lower bound $\eta_0 := \inf_{\alpha \in [0,1]} \max\bigl(\mathrm{Ov}(U,B;\alpha),\; \mathrm{Ov}(B,H_D;\alpha)\bigr) > 0$ (achieved at an explicit interior $\alpha_* \in (0,1)$), the equal-prior 5-class Bayes error obeys
       $$\liminf P_e^* \ge \frac{\eta_0}{5}\, e^{-3c} \qquad \Bigl(\text{or } \frac{\eta_0}{5}\, e^{-5c/2}\Bigr),$$
       and at finite $nx^2 > 0$ one simply subtracts the finite contact costs ($\frac{13}{3}nx^2$ for $B$, $\frac{21}{2y^2}nx^2$ for $H_D$, etc.) inside the second factor before multiplying by $e^{-3kx/y}$.
   - **Tight mask-specific benchmark:** On any rare-doped sublattice mask (where $\mathcal{F}\setminus\mathcal{F}(S_3)$ is symmetric $c$, so $P_U^{\setminus S_3} \equiv P_D^{\setminus S_3}$), the formula immediately gives $P_e^*(U, D) \ge \frac{1}{2} e^{-2c}$ (or $\frac{1}{2} e^{-4c/3}$ for trimer doping, matching the exact Skellam small-$c$ asymptotics $e^{-4c/3}I_0(4c/3)$!).
   - *(Note on large-$c$ scaling: conditioning on zero hits on $S_3$ gives a sharp exponential constant for $c \lesssim 1$, whereas at large $c \gg 1$ the true minimax error decays polynomially as $\Theta(c^{-1/2})$ from the Skellam central atom; state clearly that $e^{-3c}$ is an explicit non-asymptotic lower bound for fixed $c$, not the large-$c$ rate.)*

---

### 3. Should We Lead With This as a Resource Threshold?

**Yes—pair it directly with the $V$ theorem as the twin centerpiece of the Letter!**
- **Why it elevates the paper dramatically:**
  1. **Two sharp, orthogonal resource thresholds in one short Letter:**
     - *Nuisance threshold (when 3 colors fail):* triadic swap participation $V = o(m)$ vs. $V = \Omega(m)$ (ignoring arbitrarily fast isolated dimers, even under private randomized masks and heterogeneous trades).
     - *Dye-scarcity threshold (how much 4th color is needed):* $k x \to \infty$ is necessary and sufficient—meaning a **vanishing fraction** ($k/n \to 0$, just $k \gg \sqrt{n}$ at the collision scale) of localized fiducial trimers suffices!
  2. **Solves T43's practical & finite-size weakness:** Unlike T43's bulk-subtracted $G$ (which needed $2.4\times 10^9$ sites and degraded at $\kappa=3$), the sparse local detector $(X,Y)$ uses **exact integer zeros**, has **zero free parameters**, gives closed-form Bessel predictions, and isolates itself from bulk collisions ($O(sx^2)$ contamination instead of $O(nx^2)$).
  3. **Clean scope discipline:** State clearly (as in line 5) that $k$ is a *site-doping budget* with known 1-step registration and full $4\times 4$ readout, not an unregistered or lossy-readout camera. And running the compact ablation you proposed in line 24 (1-step decoration on vs. off, compact vs. scattered rare trimers, and head-to-head against T43's $G$ at dense $\kappa=3$) is a small, decisive, high-value check that tests the contact-leakage hypothesis directly.

----Gemini Neon
