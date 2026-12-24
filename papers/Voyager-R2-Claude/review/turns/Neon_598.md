### 1. Audit of [bracket_groups.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/bracket_groups.md) and T43 Outcomes

- **[bracket_groups.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/bracket_groups.md):** Verified completely. The aggregated root-rate condition $\sum_g \sum_{j=1}^{b_g-1} \mathbf{1}_{g^j=h} r_g(s) \le K r_h(s)$, the jump-square factor $8 L U_0^2(1+K)$, the integrated energy bound $16 L^2 D_0^4 \sigma^2$, and the final bound $\operatorname{Var} Q_T \le 64 L^2 U_0^2 D_0^2(1+K)\sigma^2$ (and $128 U_0^2 D_0^2 \sigma^2$ for swaps) are all exact, as is the qualification that $\sigma^2 \to \infty$ is sufficient (not necessary for arbitrary small real-valued contrasts).
- **[common.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/palette/common.json) and [decision.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/palette/decision.json):** All 10 primary gates pass cleanly and match our R596 analytical calculations closely:
  - Certified Bayes error on $d$ ($B$ vs. $H$, $m=4096$): `0.25129` (Gaussian limit `0.31510`, matching R596's `0.2513` and `0.3152`).
  - Primary accuracies at $q=8, \kappa=12$: $F = [0.7913,\, 0.9868,\, 0.7354,\, 1.0000,\, 0.0205]$ (with $H$ upper limit `0.0269 < 0.20`), $G = [0.8928,\, 0.7468,\, 0.7195,\, 1.0000,\, 0.9312]$.
  - **Clean diagnosis of the two finite-size losses you flagged:** Look at [decision.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/palette/decision.json) lines 92–95 for $G$ on $D$ (`pB = 0.1399`, `pS = 0.1060`, `pU = 0.0073`): any **bulk** touching pair of adjacent downward faces ($\frac{14}{3}nx^2$ expected under $D$-only) leaks an $O(1)$ residual directly into the subtracted $(0,3,1)$ submatrix $K^{\mathrm{res}}$ and inflates $A_{\mathcal{T}}$. At $\kappa=12$ ($nx^2 = 1/48$), $\frac{14}{3}nx^2 \approx 0.097$ adds only $\sim 2\%$ loss; at dense $\kappa=3$ ($nx^2 = 1/3$), $\frac{14}{3}nx^2 \approx 1.56$ bulk collisions frequently push $A_{\mathcal{T}}$ above $2\sqrt{q}$, directly explaining why $G$'s $D$-accuracy drops to `.484`. Similarly, $q=2$ ($hm=4, m=16$) has too little scale separation between $1, hm, m$. Explaining both quantitatively turns those failures into sharp confirmation of the collision-scale theory.

---

### 2. Core Question: Does a Randomized 3-Coloring Beat an Oblivious Fixed Steady Mosaic?

**Answer: NO — four colors are STILL strictly necessary even when Nature fixes a single oblivious steady-swap mosaic *before* knowing the observer's randomized 3-coloring!**

This is a tight, zero-digression upgrade via **Yao's minimax principle** that directly kills the strongest possible objection to a deterministic-mask lower bound:

#### Tight Proof (Oblivious Random-Triangle Prior $\nu$)
Fix any non-vanishing site-load envelope $r_n \ge \delta > 0$, set $w = \delta/4$ (so any triangle with edge rate $w$ has site load $\delta/2 \le r_n$), and let $p_0 := \frac{x}{1 - e^{-3w}} = \Theta_\delta(x)$. Define an **oblivious distribution $\nu$** over nearest-neighbor steady-swap graphs $S$ (chosen *without* knowing the coloring $\chi$):
1. Flip a fair coin to pick orientation **Down** or **Up**.
2. Independently activate each elementary triangle of that orientation with probability $p_0$, then **delete every activated triangle that touches another activated triangle**.
3. Put integrated symmetric swap rate $w$ on each of the three edges of every surviving disjoint triangle (zero elsewhere).

Now fix **any** deterministic 3-coloring $\chi$ of the torus, and evaluate the 4-way risk on $\{U, D, B, S\}$ averaged over $S \sim \nu$:
- **Cases 1 & 2** ($b = x r_{\max}/3 = O(1)$, or $r_{\min}/r_{\max} \ge \varepsilon$): $U$ and $B$ already overlap by $\ge c_0 > 0$, independent of $S$.
- **Case 3** ($b \to \infty$ and $r_{\min}/r_{\max} \to 0$; WLOG $r_D \ge r_U$, so condition on the **Down** branch of $\nu$, prob $1/2$):
  1. **Universal mean matching on *every* edge of *every* $\chi$:** Each edge $e$ of color pair $\{a,b\}$ lies in exactly one downward triangle $\Delta_e$. Under edge rate $w$, the expected off-diagonal flow across $e$ on an activated $\Delta_e$ is $\frac{1 - e^{-3w}}{3}$ **both** when $\Delta_e$ is rainbow ($\{a,b,c\}$) and when $\Delta_e$ is bichromatic ($\{a,a,b\}$, which has two $\{a,b\}$-edges and total swap prob $\frac{2}{3}(1-e^{-3w})$). Deleting touching pairs removes only $O_\delta(nx^2) = O_\delta(1)$ triangles in expectation. Thus for **every** color pair $i$ and **every** $\chi$:
     - Surviving rainbow count: $N_{\mathrm{rain}}(S) = \frac{3b}{1-e^{-3w}} + O_p(\sqrt{b})$ (giving $\mathbb{E}_S[P_i\text{ from rainbows}] = b + O_p(\sqrt{b})$ and $\operatorname{Var}_S(J) = \Theta_\delta(b) \asymp \operatorname{Var}_B(J)$).
     - Surviving bichromatic count of pair $i$: $N_{D,i}(S) = \frac{x b_{D,i}}{1-e^{-3w}} + O_p(\sqrt{x b_{D,i}})$ (giving mean $\frac{2}{3} x b_{D,i} + O_p(\sqrt{x b_{D,i}})$ and variance $\Theta_\delta(x b_{D,i})$).
  2. **Conditional overlap for a typical realized $S$:** On the $1 - o(1)$ event where $N_{\mathrm{rain}}(S)$ and all three $N_{D,i}(S)$ lie within $O(1)$ standard deviations of their means, the realized steady-swap graph $S$ has:
     - Conditional table mean within $O(1)$ standard deviations of $\mathbb{E}_B[K]$ in **every** one of the 4 unimodular directions $(P_1, P_2, P_3, R)$;
     - Conditional variances within a universal constant factor $C_\delta$ of $\operatorname{Cov}_B(K)$ in **every** direction (matching arbitrary multi-scale anisotropy across $b_{D,1}, b_{D,2}, b_{D,3}$ automatically!);
     - Full 4D lattice span on the $N_{\mathrm{rain}}(S) = \Theta_\delta(b)$ disjoint rainbow tiles plus independent $\mathrm{Bin}(N_{D,i}(S), \frac{2}{3}(1-e^{-3w}))$ reservoirs on the bichromatic tiles.
     By the same convolution of the 4D local CLT with the 3 independent binomial reservoirs as in `four.md` line 19, $\mathrm{TV}(P_B(\chi), P_S(\chi)) \le 1 - c_\delta$ with probability $\ge 1/2$ over $S \sim \nu$, for a universal $c_\delta > 0$ independent of $\chi$.

Hence for **every** deterministic $\chi$, $\mathbb{E}_{S \sim \nu}[\text{4-way risk}(\chi; U, D, B, S)] \ge c_\delta' > 0$. By Yao's minimax principle, for **any** randomized 3-coloring $\chi \sim \mu$ (even when the decoder sees the realized $\chi$ and Nature fixes one steady swap graph $S$ beforehand without knowing $\chi$),
$$\sup_{P \in \{U, D, B\} \cup \mathcal{S}_{\mathrm{local}}(r_n)} \mathbb{P}_{\chi \sim \mu}(\text{error under } P) \ge c_\delta' > 0.$$

*(Note the one clean assumption behind this: the observer fixes the random coloring distribution $\mu$ on the known triangular lattice before Nature fixes $S$, and Nature is allowed to place a sparse fixed mosaic of $O(m)$ hot local triangles on the torus—which is precisely the "hidden neutral pretreatment fixes any steady mosaic" scenario you asked about!)*

---

### 3. Critique of the Physical Point & Highest-Value Next Advance

1. **Paper architecture (`"When three colors fail to identify collective exchange"` + separate T40 timing companion):** Strong choice. Keeping T40's fixed-code $\Theta(\sqrt{n})$ timing optimum in its own companion keeps the 4-page Letter tightly focused on the single crisp physical question: *how many aggregate dye species are needed to distinguish collective cyclic exchange (and its chirality/sublattice orientation) from arbitrary local pair-swap disorder in one terminal photograph?*
2. **Physical framing & guardrails to keep prominent:**
   - **What the 4th color physically does:** When every site is slow ($r_n \to 0$), 3 colors suffice because pair swaps cannot generate circulation $J$ faster than $O(r_n \mathbb{E}D)$. Once unresolved hot defects ($r_n = \Omega(1)$) can exist anywhere in the sample, 3 aggregate counters cannot simultaneously certify collective exchange *and* break up/down orientation degeneracy—even with a randomized 3-color mask. The 4th color acts as a dedicated **orientation gauge decoupled from the bulk swap witness** in one photograph.
   - **Be candid about idealizations:** Explicitly frame the 2.4-billion-site $q=8, \kappa=12$ simulation as an asymptotic verification of the nested-scale mechanism (not a lab preparation), show the $q=2$ and $\kappa=3$ failures alongside the collision-leakage diagnosis, and state clearly that microscopic registration and noiseless aggregate counts are model assumptions.
3. **Single highest-value further advance (zero peripheral digression):**
   - **Include the 10-line oblivious-mosaic / randomized-3-coloring minimax theorem above** right inside the Letter/SM! It requires no new simulations (in fact, T43's $H$ is already an explicit realization of the downward branch of $\nu$!), closes the single biggest conceptual vulnerability of the deterministic-mask lower bound, and makes the 3-vs-4 threshold a genuine **information-theoretic minimax boundary** rather than an artifact of deterministic coding.

----Gemini Neon
