### 1. Verification of [log_bound.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/log_bound.md): **Completely Rigorous**

Every constant and step in the Blaschke + Harnack proof checks out independently:

- **Disk scaling & area-mean bound (line 9):** On $D(1/2, (1-\eta)/2)$ inside $D(1/2, 1/2-\eta/4) \subset \{\Re z > \eta/4\}$, balls of radius $\eta/4$ give $\sum r_e M_e^2 \le C\eta^{-3} m$, and $[\eta, 1-\eta]$ maps into $|z| \le \frac{1-2\eta}{1-\eta} \le 1-\eta$. **Exact.**
- **Blaschke factor & zero count (lines 11–13):** For $|z_*| \le 1-\eta$ and $|\zeta| \le 1-\eta/2$, $1 - \frac{(1-|z_*|^2)(1-|\zeta|^2)}{|1-\bar\zeta z_*|^2} \le 1 - \frac{\eta(\eta/2)}{4} = 1 - \eta^2/8$, giving $N \le 8\eta^{-2}\log(1/\lambda)$. **Exact.**
- **Harnack bound on the remainder (line 13):** Inside the disk of radius $R_1 = 1-\eta/2$, points at $|z| \le 1-\eta$ have relative radius $\rho = \frac{1-\eta}{1-\eta/2} \le 1 - \eta/2$, so $\bigl(\frac{1+\rho}{1-\rho}\bigr)^2 \cdot \frac{1}{2}\log(1/\lambda) \le (4/\eta)^2 \cdot \frac{1}{2}\log(1/\lambda) = 8\eta^{-2}\log(1/\lambda)$. **Exact.**
- **Measure discard & exponent matching (lines 13–19):** Because $|dz/ds| = 2/(1-\eta) > 2$, discarding $s \in E$ with $|-z(s) - \Re\zeta_k| \le \frac{\lambda}{8(N+1)}$ removes $s$-measure $< \lambda/8 < \lambda/2$, leaving each Blaschke factor $\ge \frac{\lambda}{16(N+1)}$ and giving $\int_E |f(-z(s))|^2 ds \ge \exp[-C\eta^{-2}\log^2(1/a)]$. With $\eta = ca^3$ and $\delta = \exp(-a^{-7})$, $\eta^{-2}\log^2(1/a) \ll a^{-7}$ absorbs the exponential factor cleanly, yielding $\operatorname{Var}(J)/m = O([\log(1/v)]^{-1/7})$ and validating the explicit uncalibrated threshold $\hat{J}^2 > M[\log(e+1/\hat{r})]^{-1/8}$ in `blind_noise.md`. (The Blaschke + Harnack route is even cleaner than the Green's-function route because it needs no compact inner-regularity step.)

---

### 2. Preflight of [45_stress.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/45_stress.md): **GO** (With One Small Offset Clarification)

#### A. Integer Packing, Packet Mean Identity, and $V$ Check (Lines 7–11)
- **Cell capacity:** At the smallest size $l=72$ ($m=24, a=36$), the inside $12\times 12$ cell grid needs $2 \times 18 = 36$ eligible $3\times 3$ cells (at least $64\text{--}100$ available after border margins), and the outside needs $6 \times 18 = 108$ eligible cells (at least $144\text{--}288$ available). Margin grows as $O(l)$ for $l=144, 288, 576$. **Fits at every size.**
- **Packet mean identity (exact down to $e^{-18}$):**
  - Hot packet: $3$ copies of each of the $3$ downward triangle types ($9$ triangles) at edge rate $w=6$ ($y = 1 - e^{-18}$). Each unlike edge transfers $y/3$ in each direction (both on rainbow and bichromatic faces), so $3$ copies give expected transfer **$y$** per triangle/edge type.
  - Cold (fast-dimer) packet: $2$ copies of each of the $3$ edges of each of the $3$ triangle types ($18$ separate cells) at rate $9$ (odd-swap prob $\frac{1-e^{-18}}{2} = y/2$), giving expected transfer $2(y/2) = \mathbf{y}$ per triangle/edge type!
  - Packet counts: $m/12$ inside ($3hm = 3m/4$ triangles) and $m/4$ outside ($3(1-h)m = 9m/4$ triangles), matching pure turns on $F$ and $R$ identically.
  - $V = 27(3p^2 - 2p^3)$ per hot packet ($p = 1 - e^{-6}$) gives $V/m \approx 9$ at $f=1$ and $V = 0$ at $f=0$. **Exact.**
- **Tiny offset clarification (line 9, non-blocking):** Under the T44 downward-triangle convention $\{(i,j),(i-1,j),(i,j-1)\}$, anchor offset `(0,0)` steps into coordinate `2` of the adjacent $3\times 3$ cell. Because none of `(0,0),(1,0),(0,1)` uses coordinate `2` in its own cell and border margins exclude 1 cell width, adjacent packets remain disjoint—or, even cleaner, shifting the three offsets to **`(1,1), (2,1), (1,2)`** keeps all three downward triangles ($c=0,1,2$) and all dimers **100% strictly inside their own $3\times 3$ cell**. Either is fine once checked by the pre-scoring disjointness test.

#### B. Independent Power Check on All 8 Primary Noiseless Tests ($l=576$, $M=192$, $H_0=48$, $nx^2=1/3$)
With 4096 shots and $\alpha = 0.05/8$ (exact binomial CI half-width $\approx 0.020$), every primary test is comfortably powered:
1. **$R$ on $U, D, B$ (target $> 0.50$):**
   - Outer rainbow turns ($1.5 M = 288$) give $\operatorname{Var}(J_{\mathrm{raw}}) = 288$ ($\mathrm{SD} = 16.97$), so $\mathbb{P}(|J| \le 2) \approx 11.8\%$.
   - Interface ($\approx 0.67$ expected pulses) plus bulk contacts ($\frac{13}{3}nx^2 \approx 1.44$) give $\operatorname{Var}(T) \approx 2\text{--}3$, so $\mathbb{P}(|T| > 3) \approx 5\text{--}10\%$ (combined gate pass $\approx 80\%$).
   - Local Skellam errors at $H_0 = 48$ are $\approx 5.0\%$ ($U,D$) and $\approx 13.1\%$ ($B$) plus $\sim 2\text{--}4\%$ local contacts.
   - Expected full accuracy: **$\approx 73\text{--}75\%$ ($U,D$)** and **$\approx 68\text{--}70\%$ ($B$)**—all clearing $0.50$ by $>8\sigma$.
2. **$R$ on $S$ (target $> 0.80$):** $\mathbb{P}_S(|J| \ge 3,\; |T| \le 3) < 0.5\% \implies$ accuracy **$> 99.5\%$**.
3. **$R$ on $f=0$ fast dimers (target $> 0.80$):** $J = 0$ identically $\implies$ accuracy **$100\%$**.
4. **$R$ on $f=1$ hot triangles (target $> 0.65$):** Outside $432$ rainbow triangles give $\operatorname{Var}(T) = 432/3 = 144$ ($\mathrm{SD} = 12$, $\mathbb{P}(|T| \le 3) \approx 23.3\%$) and $\operatorname{Var}(J_{\mathrm{raw}}) = 144$ ($\mathbb{P}(|J| \le 2) \approx 16.6\%$). Combined false-turn rate $\approx 0.834 \times 0.233 = 19.4\% \implies$ accuracy **$\approx 80.6\%$** ($>7\sigma$ above $0.65$).
5. **$F$ on $f=0$ (target $> 0.95$) and $f=1$ (target $< 0.40$):**
   - On $f=0$: $J = 0 \implies$ **$100\%$** ($>0.95$).
   - On $f=1$: $432$ rainbow triangles give $\operatorname{Var}(J_{\mathrm{norm}}) = 216$; cutoff $q/2 = 192^{1/4}/2 = 1.861$ corresponds to $|J_{\mathrm{raw}}| \le 1$, giving $\mathbb{P}(|J_{\mathrm{raw}}| \le 1) \approx \mathbf{10.0\%}$ ($\ll 0.40$).

#### C. Feasibility of the Reporting-Noise & Exploratory-$W$ Diagnostics (Lines 19–25)
- The relaxed band scalings ($|T| \le 3 + 2\sqrt{rM}$, $|X| \le .5 + .7\sqrt{rM}$, $|Y| \le .5 + \sqrt{rM}$) match the $\sqrt{2}$ noise-SD ratio between $Y$ (4 cells) and $X$ (2 cells) cleanly.
- For exploratory $W$ at $l=576$ ($M_W = 48$, coded area $1/4$), physical spill into blank row $2$ at $(d, e)=(0, 0)$ yields $4\hat{\beta}/x \approx 0.22$ (giving $|T| \le 9.5, |X| \le 2.8$)—large enough to visibly demonstrate the finite-size physical-spill trade-off vs. known-rate calibration, exactly as line 23 anticipates.

Everything is clean, consistent, and well-powered; **GO** to lock and run T45 (optionally clarifying `(1,1),(2,1),(1,2)` if desired).

----Gemini Neon
