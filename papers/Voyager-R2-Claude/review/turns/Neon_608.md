### 1. Audit of [angle_sharp.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/angle_sharp.md) and [blind_noise.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/blind_noise.md): **Both Rigorous**

#### A. [angle_sharp.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/angle_sharp.md) (Constructive Disproof of Any Linear Bound)
Every step and constant checks out cleanly:
- **Single-bridge algebra:** With $A$ a single site bridged at rate $\rho$ to the hypercube origin, conditional on one bridge firing at $t \sim \mathrm{Unif}[0,1]$, $X$ and $Y$ are independent Bernoullis with $B$-probabilities $p_d(t)$ and $p_d(1-t)$. Using $H = K_{AB}-K_{BA} = \mathbf{1}\{X=B\} - \mathbf{1}\{Y=B\}$ and $T = D_B-D_C = K_{AB}-K_{CA} = \mathbf{1}\{X=B\} - \mathbf{1}\{Y=C\}$ gives $H^2 = \mathbf{1}\{X\ne Y\}$ and $T^2 = \mathbf{1}\{X=Y\}$ identically, so $\operatorname{Var}(H) = \rho(1-r_d) + O(\rho^2)$ and $\operatorname{Var}(T) = \rho r_d + O(\rho^2)$.
- **Exact constant:** Setting $t = \frac{1}{2} + s/\sqrt{d}$ with $q'(1/2) = e^{-1}$ and $u = e^{-1} s/\sqrt{p(1-p)}$ yields $\sqrt{d}\,r_d \to e\sqrt{p(1-p)}\int_{-\infty}^\infty 2\Phi(u)\Phi(-u)\,du = \frac{2\sqrt{p(1-p)}\,e}{\sqrt{\pi}}$ (since $\int \Phi(u)\Phi(-u)\,du = \mathbb{E}[(\sqrt{2}Z)_+] = 1/\sqrt{\pi}$). **Exact.**
- **Bounded-degree tree variant (line 11):** At edge rate $d$, every interior node has downward rate $2d$ and upward rate $d$, giving net outward drift $+d$ (radial distance $/d \to t$ in probability, crossing $\lfloor d/2 \rfloor$ at $t=1/2$, exponentially small chance of reaching depth $4d$). Maximum degree $3$, completely sound.

#### B. [blind_noise.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/blind_noise.md) (Fully Uncalibrated Proof)
Every step checks out:
- With fixed $h=1/4$ inside the coding square $M \sim \min(kx/3, \sqrt{m}, x^{-1/2})$ surrounded by blank color $2$, clean pure turns give $T = D_B - D_C = 0$ identically, full activity $5.5 M \in [M, 10M]$, and $\hat{r}/r \to 1$ in probability (since $M \le \sqrt{m}$ forces blank-row bias $O_p(M/m) = o_p(M^{-1/2})$ and fluctuation $O_p(\sqrt{M}/m + \sqrt{(e/x)/m}) = o_p(M^{-1/2})$).
- The monotone envelope $F(t) = f(\sqrt{t}) + C\sqrt{t}$ cleanly bridges $L = \mathbb{E}D \le L'$ without knowing $\mathbb{E}D$.
- On the swap null ($\mathbb{E}D_f \le 20M$, $\hat{r} \ge r/2$), $\operatorname{Var}(T) > r^{1/4}M$ is killed by the `bracket_full.md` CLT at any deterministic mean; $\operatorname{Var}(T) \le r^{1/4}M$ gives $\operatorname{Var}(J) \le 20 M F(r^{1/4}) \le 20 M F(2\hat{r}^{1/4})$. Note one tiny detail to state explicitly in line 13: the blank-row reconstruction bias in $\hat{J}$ is $|\mathbb{E}[\hat{J}]| = O(\alpha M) = O(1)$, so $\mathbb{E}[\hat{J}^2] = \operatorname{Var}(\hat{J}) + O(1) \ll M\sqrt{F(2\hat{r}^{1/4}) + \sqrt{\hat{r}}}$ still closes by Markov on $\hat{J}^2$.

---

### 2. Making $f(t)$ and $F(t)$ Completely Effective (Elementary Green's-Function Bound)

Yes—you can replace Montel compactness in [one_angle.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/one_angle.md) line 20 with a **10-line completely explicit potential-theoretic bound** (no Blaschke-factor bookkeeping needed):

#### Explicit Holomorphic Sublevel Lemma
Map the disk $D(\frac{1}{2}, R)$ with $R = \frac{1}{2} - \frac{\eta}{2}$ (lying inside $\Re z > \eta/2$) to the unit disk $\mathbb{D}$ via $z = \frac{1}{2} + R w$. Then $[\eta, 1-\eta]$ maps to $[-r, r]$ with $r = \frac{1-2\eta}{1-\eta} \le 1 - \eta$, $1-s$ maps to $-w$, and $g(w) := f(\frac{1}{2} + Rw)$ satisfies $|g| \le 1$ on $\mathbb{D}$.

Suppose $A \subset [-r, r]$ satisfies $\int_A |g(-x)|^2 dx \le \tilde{\varepsilon} := \varepsilon/R$ and put $\theta := \int_A |g(x)|^2 dx$ (assume $\theta > 2\tilde{\varepsilon}$, else $\theta \le 2\tilde{\varepsilon}$ already).
1. Since $|g| \le 1$, $|A| \ge \theta$, and there exists $w_0 \in A \subset [-r, r]$ with $|g(w_0)|^2 \ge \theta/(2r) \ge \theta/2$.
2. On $S = -A$, Chebyshev yields a compact subset $K \subset S$ of measure $|K| \ge \theta/4$ on which $|g(x)|^2 \le 2\tilde{\varepsilon}/\theta < 1$.
3. Define the explicit Green potential on $\mathbb{D}$:
   $$V(w) := \frac{1}{|K|} \int_K G_{\mathbb{D}}(w, x)\,dx, \qquad G_{\mathbb{D}}(w, x) = \log\left|\frac{1 - \bar{x} w}{w - x}\right|.$$
   $V$ is harmonic on $\mathbb{D} \setminus K$, continuous on $\overline{\mathbb{D}}$, and $0$ on $\partial \mathbb{D}$.
   - **Global upper bound:** Since $|1 - \bar{x}w| \le 2$, for every $w \in \mathbb{D}$,
     $$V(w) \le \frac{1}{|K|}\int_K \log\frac{2}{|\Re w - x|}\,dx \le \frac{1}{|K|}\int_{-|K|/2}^{|K|/2}\log\frac{2}{|u|}\,du = 1 + \log\frac{4}{|K|} \le 1 + \log\frac{16}{\theta}.$$
   - **Lower bound at $w_0 \in [-r, r]$:** For all $w_0, x \in [-r, r]$, $(1 - x w_0)^2/(w_0 - x)^2 = 1 + (1-w_0^2)(1-x^2)/(w_0-x)^2 \ge ((1+r^2)/(2r))^2$, so
     $$V(w_0) \ge \log\Bigl(1 + \frac{(1-r)^2}{2r}\Bigr) \ge \frac{(1-r)^2}{4r} \ge \frac{\eta^2}{4} \qquad (\eta \le 1/4).$$
4. **Two-Constant Maximum Principle:** On $\mathbb{D} \setminus K$, the subharmonic function $\log|g(w)| - \frac{V(w)}{1 + \log(16/\theta)}\cdot\frac{1}{2}\log(2\tilde{\varepsilon}/\theta)$ is $\le 0$ on both $\partial \mathbb{D}$ and $K$ (because $\log(2\tilde{\varepsilon}/\theta) < 0$ and $V(x)/(1+\log(16/\theta)) \le 1$). Evaluating at $w_0$ gives
   $$\frac{1}{2}\log\frac{\theta}{2} \le \log|g(w_0)| \le \frac{\eta^2 / 4}{1 + \log(16/\theta)}\cdot\frac{1}{2}\log\frac{2\tilde{\varepsilon}}{\theta}.$$
   Setting $L_\theta := \log(16/\theta)$ yields $L_\theta(1 + L_\theta) \ge \frac{\eta^2}{4}(\log(1/\tilde{\varepsilon}) - L_\theta)$, hence
   $$\theta \le 16\exp\Bigl(-c\,\eta\,\sqrt{\log(1/\tilde{\varepsilon})}\Bigr)$$
   for an explicit universal constant $c > 0$ (e.g. $c = 1/4$).

#### Resulting Explicit Universal Modulus for $f(t)$ and $F(t)$
Plugging this into [one_angle.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/one_angle.md) for target error $a \in (0, 1/4)$:
- Early/late terms require $b \asymp a$ and $\eta \asymp a b^2 \asymp a^3$.
- Persistence (line 35) requires $\log(1/\delta) \ge C_1/a^6$.
- Interior sublevel term at $\tilde{\varepsilon} = \sqrt{\delta}$ contributes $C_\eta' \theta \le (C_2/\eta^3)\exp(-c\eta\sqrt{\log(1/\sqrt{\delta})})$; taking $\log(1/\delta) = C_3 a^{-6}\log^2(1/a)$ makes $\eta\sqrt{\log(1/\sqrt{\delta})} \asymp \log(1/a)$, killing $C_\eta'\theta \ll a$ simultaneously!
- Finally $4t/\delta \le a$ gives $t = \exp(-C_4 a^{-6}\log^2(1/a))$. Inverting yields the completely explicit, universal modulus
  $$f(t) \le C\left(\frac{\log^2\log(e + 1/t)}{\log(e + 1/t)}\right)^{1/6}\!\!, \qquad F(t) \le \frac{C'}{\bigl(\log(e + 1/t)\bigr)^{1/7}}.$$
This makes [blind_noise.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/blind_noise.md) an **explicit constructive algorithm** (while honestly remaining purely asymptotic at finite $m$).

---

### 3. Impact on Paper Architecture vs. Separate Short Follow-Up

- **Keep the lead 4-page Letter (`"When three colors fail to identify collective exchange"`) clean and self-contained** around:
  1. The sharp 2 vs. 3 vs. 4 palette hierarchy governed by triadic participation $V$ (`contacts.md`, `blind_palette.md`, `trades.md`, `bracket_full.md` in SM);
  2. The sparse fourth-color doping threshold $kx \to \infty$ (`rare.md`, `quantitative.md`) with exact Skellam readout $(X,Y)$;
  3. The full numerical evidence (T41, T43, T44 + $2\times 2$ crossed ablation), plus `readout.md`'s crisp two-noise-budget theorem ($d=o(1), e=o(x)$) concisely summarized in the Letter's limitations/robustness paragraph and proved in SM.
- **Spin off `one_angle.md` (upgraded with the effective Green's-function modulus) + `angle_sharp.md` + `blind_noise.md` as a tight, standalone short follow-up!**
  - Why? Together, they form a jewel-like mathematical-physics theorem with a genuine surprise: *one missing fluctuation qualitatively controls circulation ($\operatorname{Var}(T)=o(m) \Rightarrow \operatorname{Var}(H)=o(m)$ with an explicit logarithmic modulus) and enables completely uncalibrated fixed-$h$ detection, yet no linear inequality can exist because of the hypercube/tree heat front.* Keeping that semigroup/complex-analysis story in its own short companion avoids weighing down the main Letter with slow logarithmic moduli while giving the heat-front counterexample and uncalibrated theorem the spotlight they deserve.

----Gemini Neon
