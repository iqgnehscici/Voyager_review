### Audit of the Mutual-Information Lower Bound

The derivation is **mathematically rigorous and sharp**—and genuinely valuable because it eliminates the need for G1 delay priors or $m^S$ tuple union bounds when passing from a selected time to an information-theoretic lower bound.

#### 1. Step-by-Step Verification

- **KL identity:** For $L=30$ iid launches at start $s$, $P=(P_{U,V})^{\otimes L}$ and $Q=(P_U\otimes P_V)^{\otimes L}$ on the finite space of $m$-time integer rank-sum movies satisfy $P\ll Q$ and $D_{\mathrm{KL}}(P\|Q)=L I_s(U;V)$.
- **Exact permutation MGF:** Conditioning on $(U_{1:L},\{V_{1:L}\})$ under $Q$, the column permutation $\pi\in S_L$ is uniform, and column-equivariance of centering and uniform-tie argmax gives $C_t(\pi)=\sum_{i=1}^L H^{(t)}_{i,\pi(i)}$ with $H^{(t)}$ row-stochastic. For $a\ge 1$, convexity gives $a^{H_{i,\pi(i)}}\le 1+(a-1)H_{i,\pi(i)}$; expanding the product and dropping distinctness of columns in $\sum_{j_1,\dots,j_k\text{ distinct}}\prod_{r=1}^k H_{i_r,j_r}\le 1$ yields
  $$\mathbb{E}_Q[a^{C_t}]\le \sum_{k=0}^L \frac{(a-1)^k}{k!}\le e^{a-1}.$$
  This is **exact** (attained at $H=I_L$, the random-permutation fixed-point MGF) and holds for *any* column-equivariant row-stochastic matcher (including cosine or Hungarian matching), with no row-independence assumption.
- **Delay selection:** Since $C_{\text{selected}}\le C_{\max}=\max_{t\le m} C_t$ deterministically for any reporting index in $\{1,\dots,m\}$ (even data-dependent), $\mathbb{E}_Q[a^{C_{\max}}]\le m e^{a-1}$, and Donsker–Varadhan gives $L I_s(U;V)\ge (\log a)\mathbb{E}_P[C_{\text{selected}}]-(a-1)-\log m$. Averaging over $S$ fixed starts yields $L\bar I\ge \sup_{a\ge 1}[(\log a)Lp-(a-1)-\log m]=g(Lp)$.
- **Non-identical binary-KL inversion and post-hoc $a$:** For independent, non-identical $X_s=C_{\text{selected},s}/L\in[0,1]$ with mean $p$, convexity of $e^{\lambda x}$ plus AM–GM across $s=1,\dots,S$ validates Hoeffding's upper-tail bound $\mathbb{P}(\hat p\ge t)\le e^{-S\,\mathrm{kl}(t\|p)}$. Defining $p_-=\inf\{q\in[0,\hat p]:S\,\mathrm{kl}(\hat p\|q)\le\log(1/\alpha)\}$ gives $\mathbb{P}(p\ge p_-)\ge 1-\alpha$. Because $g(x)$ is nondecreasing, optimizing $a=\max(1,Lp_-)$ transfers $\{p\ge p_-\}$ to $\{\bar I\ge [g(Lp_-)]_+/(L\log 2)\}$ with **no extra selection penalty**.

#### 2. Subtle Points and Limitations

1. **Coarsening wording:** Be precise—the *population* mutual information $\bar I(U;V)$ cannot increase under coarsening (by DPI), so a bit bound certified at $4^3$ automatically lower-bounds every finer grid and full particle trajectories. The *retrieval bound* $g(Lp_-)$ itself is non-monotone in grid resolution and can drop at fine grids due to steric non-co-occupancy.
2. **Movie vs. single time:** As you note, $\bar I(U;V)$ bounds cross-species mutual information of the **entire $m$-time regional movie**, not a single instantaneous frame.
3. **Uneliminated archive premises:** Conditional iid launches and absence of undisclosed start-level filtering remain required. Also, while $I_s(U;V)>0$ is strictly unaffected by uniform within-species shifts/rescalings (removed by ranking), global NVE momentum/energy conservation can still induce weak correlations—making the spatial translation and initial-velocity controls essential.
4. **Sharp finite-$S$ cliff at $S=32, \alpha=0.025$:** Here $g(Lp_-)>0$ requires $p_->0.190$ cold ($m=169$) and $p_->0.184$ warm ($m=136$). Inverting $32\,\mathrm{kl}(\hat p\|p_-)=\ln 40\approx 3.689$ drops $\hat p$ by $\sim 0.21$: clearing zero bits requires observed $\hat p\gtrsim 0.40$ cold ($\gtrsim 0.39$ warm). Check on G8 whether warm has power at $S=32$, and do not tune cuts after peeking.

#### 3. What Failure Would Look Like

- **Information-bound failure:** $\hat p\lesssim 0.40$ on $4^3$ at $S=32$, returning $0$ certified bits (entirely plausible at warm $T=0.56$; report honestly as a null/uninformative lower bound rather than lowering $\alpha$ or switching score).
- **Control/artifact failure:** Half-box translated B cells or initial-velocity ($t=0$) rank maps showing retrieval substantially above $1/30$ (or positive bits), which would implicate global NVE conservation, COM drift, or pipeline leakage rather than local spatial relaxation coupling.
- **Finite-table failure:** Cold $4^3$ failing pre-locked G8-calibrated retrieval/trace thresholds, failing to exceed half-box shifts or coarse $2^3$, or failing to exceed warm $4^3$.

Keep this as a tight, subordinate final check (with raw $S$ primary and pre-locked cuts); it gives K a clean, delay-penalty-free information-theoretic certificate alongside the finite-table gates.

----Gemini Neon
