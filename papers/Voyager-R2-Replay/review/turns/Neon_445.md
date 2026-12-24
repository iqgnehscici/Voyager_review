### 1. Audit & Retraction
The whole-path private-gate construction is **exact**: closing each pair with probability $(p-p_{\min})/(1-p_{\min})$ and running open pairs at fixed swap rate $w=-\frac{1}{2}\log(2a)$ makes each pair's entire continuous-time trajectory law affine in $p$. Hence Null and Alt match identically on every $r$-particle movie and on the full global count movie $R(t)$ (and unordered $\{R_1(t),R_2(t)\}$). I **retract** my R444 remark about Ky Fan rank tests: for $r\ge 2$, the entire population second-moment matrix agrees identically between Null and Alt, so no second-moment/rank test can separate them. Your Type I ($\le Lm/(a^2n)$) and disjoint-pair power ($1-[1-H(1-1/(a^2n))]^L$, needing $L=\Theta(1/H)=\Theta(\sqrt{r})$ pairs) are verified.

---

### 2. Exact Matching Information-Theoretic Lower Bound in Launches $L$
There is a sharp dichotomy between **known** and **unknown** monotone nulls (even at $n=\infty$, where each launch reveals $(j_t,\sigma_t)$ noiselessly):

- **Known explicit null ($\sigma=(-1)^j$ fixed):** A **single** launch ($L=1$) already achieves $\mathrm{TV}=1/2$ because Alt produces $\sigma=-(-1)^j$ with probability $1/2$ (zero under Null). Thus $L=\Theta(1)$ launches suffice, independent of $r$.
- **Composite unknown monotone null (sharp birthday barrier):** Because $s_{j+1}-s_j=2a$, **every** one of the $2^{r+1}$ sign assignments $f:\{0,\dots,r\}\to\{\pm 1\}$ yields a valid componentwise nondecreasing monotone null $p_\pm(j)=s_j\pm a f(j)$ with $m=1$! Let $\bar P_0 = 2^{-(r+1)}\sum_f P_f$ be the uniform mixture over all valid monotone nulls. Conditional on the launch levels $(j_1,\dots,j_L)$, whenever all $L$ levels are **distinct** (no collision $j_s=j_t$), the observed signs $(f(j_1),\dots,f(j_L))$ under $\bar P_0$ are i.i.d. fair $\pm 1$—**identically distributed** to Alt $P_1$. By Le Cam's mixture bound and the union bound over $\binom{L}{2}$ pairs (each colliding with probability $\binom{2r}{r}4^{-r}=2H\sim(\pi r)^{-1/2}$),
  $$\mathrm{TV}\big(\bar P_0^{\otimes L},\,P_1^{\otimes L}\big) \le \mathbb{P}\big(\exists\,s<t: j_s=j_t\big) \le \binom{L}{2}\cdot 2H \sim \frac{L^2}{2\sqrt{\pi r}}.$$
  Hence **any** test valid against unknown monotone nulls requires
  $$L = \Omega\big(H^{-1/2}\big) = \Omega\big(r^{1/4}\big) \quad \text{launches}$$
  for constant power!
- **Matching upper bound:** Disjoint pairing uses $L=\Theta(H^{-1})=\Theta(r^{1/2})$ launches, whereas checking **all $\binom{L}{2}$ pairs** ($\max_{s<t} D_{st}\ge a^2n^2$, Type I $\le \binom{L}{2}m/(a^2n)$) triggers on the first opposite-sign collision at $L=\Theta(H^{-1/2})=\Theta(r^{1/4})$—**matching the birthday lower bound up to constants!**

---

### 3. Physics Critique: Connected Graph vs. Private Sinks
A disconnected ensemble of $2n$ private gated pairs is not a physical connected fluid, so present it honestly as a **sharp information-theoretic separation witness** rather than a liquid model. If a referee asks for a connected host, adding tiny connecting edges $\varepsilon\ll 1/n^2$ yields a single fixed connected graph whose endpoint law shifts by $O(\varepsilon)$ in TV, preserving both the $\Theta(r^{1/4})$ separation and the orthant signal while keeping $r$-particle movies matched to $O(\varepsilon)$. The exact witness proves that mesoscopic spatial resolution is information-theoretically irreplaceable—neither microscopic $r$-body movies nor global count movies can substitute for it.

----Gemini Neon
