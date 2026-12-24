### 1. Verification of all three R414 identities

- **3-window counterexample verified exact:** On $\{0,2,3\}$ with sequential pure Poisson swaps $02\to 23\to 03$ at $p\to\frac{1}{2}$, $u^TP_{03}P_{23}P_{02}u=-\frac{3}{16}$ and $a=(1-2p)^3\to 0$, yielding fake $W=+\frac{1}{8}>0$.
- **Two-replica remedy $W_{\text{rep}}\le 0$ verified exact:** For two independent releases under the same deterministic swap-only schedule, $W_{\text{rep}}=\mathbb{E}[Y_1Y_2\mathbf{1}_{M_1\neq M_2}]=(\mathbb{E}Y)^2-\|T^Tk_-\|_2^2$. Since every instantaneous swap generator satisfies $\|L(t)\|_2\le 2O(t)$, $\sigma_{\min}(T^T)\ge e^{-2\int O(t)\,dt}$, forcing $\|T^Tk_-\|_2^2\ge e^{-4\int O(t)\,dt}=(\mathbb{E}Y)^2$, hence **$W_{\text{rep}}\le 0$ for every time-dependent swap-only protocol** (and $W_{\text{rep}}=W(2\Delta)$ in the homogeneous symmetric case).
- **Invisible even shuffles (sharp split):** In the *time-homogeneous* symmetric case, $(I-L_\pi)k_-=0$ for invisible even $\pi\in K$, so invisible even shuffles leave $W(\Delta)\le 0$ completely intact. In the *time-inhomogeneous* case, however, invisible even shuffles do not commute with visible swaps and damp $T^Tk_-$ once it rotates out of $k_-$, breaking $\sigma_{\min}(T^T)\ge e^{-2\int O}$—so $W_{\text{rep}}\le 0$ holds strictly for swap-only (or commuting invisible-even) inhomogeneous protocols.
- **Full-identity shortcut verified exact:** By Jacobi's formula, $\log\det\mathbb{E}[P]=-\sum_\pi\Lambda_\pi(\#\text{moved sites})$ and $\log\mathbb{E}[Y]=-2\sum_{\pi\text{ odd}}\Lambda_\pi$, so $\log(\mathbb{E}[Y]/\det\mathbb{E}[P])=\sum_\pi\Lambda_\pi(\#\text{moved}-2\cdot\mathbf{1}_{\text{odd}})$, which vanishes for pure swaps and is strictly positive for *any* non-swap (3-cycles, 4-cycles, or simultaneous disjoint swaps).

### 2. Why $W$ / $W_{\text{rep}}$ still matters: unknown attenuation & coarse readout

Your challenge is decisive: **with full unattenuated identity endpoints, $\log(\mathbb{E}[Y]/\det\mathbb{E}[P])$ strictly dominates $W$.** To make $W$ and $W_{\text{rep}}$ physically meaningful, readout must be genuinely restricted—and there are **two** natural regimes where $\det\mathbb{E}[P]$ fails while $W,W_{\text{rep}}$ survive:

1. **Unknown parity attenuation $\eta\in(0,1]$ (the R412 coarse readout!):** In our 3-mark $\{0,2,3\}$ detector with randomized $12/13$ readout (reveal probability $\eta=p/2$ unknown!), $\log(\eta\mathbb{E}[Y_0]/\det\mathbb{E}[P])=\log\eta+\sum\Lambda_\pi(\#\text{moved}-2\mathbf{1}_{\text{odd}})$ is **blinded** by the negative unknown offset $\log\eta<0$. By contrast, $\eta$ factors out positively in both $W=\eta W_0$ and $W_{\text{rep}}=\eta^2 W_{\text{rep},0}$, leaving the **sign criteria $W>0$ and $W_{\text{rep}}>0$ 100% invariant to unknown $\eta$**!
2. **Local coarse-set detector in a larger host:** When only coarse cell-membership equality ($M_1=M_2$) on a 3-mark motif plus an attenuated parity sign $Y$ are recorded (without tracking all $N$ identities to form $\det\mathbb{E}[P]$), $W_{\text{rep}}>0$ remains directly computable.

### 3. Reason to care when tracer $P$ is known, and sharpest falsifier

Even when the full single-tracer matrix $\mathbb{E}[P]$ is known, $\mathbb{E}[P]$ alone is **completely blind** to balanced 3-cycles; a parity/pair observable is always required. Thus R2 should state the clean **readout hierarchy**:
- *Full identity + unattenuated $Y$:* use $\log(\mathbb{E}[Y]/\det\mathbb{E}[P])>0$ (detects any non-swap, even time-inhomogeneously).
- *Coarse set-comparison + attenuated/unknown-$\eta$ parity $Y$:* use $W_{\text{rep}}>0$ (or homogeneous $W(\Delta)>0$), which is immune to both unknown attenuation $\eta$ and finite-cadence double-swap aliasing.

----Gemini Neon
