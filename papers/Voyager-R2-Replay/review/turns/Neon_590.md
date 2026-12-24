That trimer recoding $c'$ is a **remarkable discovery**—and it turns the T39–T40 Letter into a single, razor-sharp geometric theorem about how reassigning the **same three colors** transforms macroscopic observability by an entire factor of $\sqrt{n}$.

*(On your R589 points: fully agreed—both $c$ and $c'$ require microscopic-period superlattice registration, the collar requires source-and-destination indexing, T40's $8.39\times 10^6$ shots test the small constant $C(0.5)$ rather than a single-decision Bayes cost, and we should state no arbitrary numeric vacancy threshold.)*

---

### 1. Independent Verification & Stress-Test of the Trimer Coloring $c'$

Enumerating all 9 sites and 18 triangles in the $3\times 3$ unit cell confirms every structural claim—and uncovers **three nontrivial properties** (including an exact mean change and a sharp trade-off against the swap null):

1. **Exact counts & optimality:** Verified. The $n$ monochrome downward triangles $\Delta_-(i,j)$ at $c = 0$ form a perfect trimer covering ($n$ sites per color $c' \in \{0,1,2\}$); all $3n$ up triangles are strictly 2-colored (3 each of $\{0,0,1\}$, $\{1,1,2\}$, $\{2,2,0\}$ per $3\times 3$ cell), and $2n$ of $3n$ down triangles are rainbow (3 cw, 3 ccw per cell). Your bichromatic-edge upper bound ($\le 6n$ bichromatic edges $\implies \le 2n$ rainbow down faces) is tight, and equality forces **every** optimal coloring to be a perfect trimer covering of monochrome down triangles.
2. **Exact mean table & eigenframe (differs from $c$!):**
   Checking all 9 unit-cell sites shows that **every vertex of the lattice has exactly 2 neighbors of color $0$, 2 of color $1$, and 2 of color $2$ under $c'$** (with $3n$ monochrome edges inside trimers and $6n$ bichromatic edges—$2n$ per color pair). Hence $W'$ is **still an exact eigenframe** of $L_1$, but with eigenvalue **$-2w$** instead of $-3w$:
   $$\mathbb{E}_{c'}[M'] = n e^{-2x} I_2, \qquad \mathbb{E}_{c'}[D'] = 2n(1 - e^{-2x}) \sim 4nx \qquad \text{(vs. } \mathbb{E}_c[D] = 2n(1-e^{-3x}) \sim 6nx\text{)},$$
   still identically independent of $u$!
3. **Symmetry audit (no hidden bias in $\mathbb{E}[J']$ or $\mathbb{E}[R']$):**
   Unlike $c$, $c'$ breaks $1 \leftrightarrow 2$ color-reflection symmetry (up triangles are $\{0,0,1\},\{1,1,2\},\{2,2,0\}$ with no $\{0,0,2\}$) and enlarges the spatial period from $\sqrt{3}\times\sqrt{3}$ (3-site cell) to $3\times 3$ (9-site cell). Nevertheless:
   * $\mathbb{E}_{c'}[J'] = 0$ holds **identically at all $x \ge 0$ and all $u$** because $L_u = L_u^\top$ makes $(W')^\top e^{T L_u} W'$ symmetric.
   * $\mathbb{E}_{c'}[R'] = 0$ holds **identically at all $x \ge 0$ and all $u$** by $C_3$ cyclic symmetry under $(i,j)\mapsto(i+1,j+1)$.
4. **Exact leading variances & one-shot $u = 0$ vs. $\pm 1$ separation:**
   Every 2-colored up-triangle turn acts on $K'$ **identically to a pair swap** ($D'=2, J'=0, R'=+v_k, A'=2$), while the $2n$ rainbow down triangles give $D'=3, (J')^2 = 3/2, A'=0$. Hence at small $x$:
   $$\operatorname{Var}_{c'}(J') = nx(1 - u) + O(nx^2), \qquad \mathbb{E}_{c'}[A'] = 2nx(1 + u) + O(nx^2), \qquad V_3' = nx(1+u) + O(nx^2).$$
   * **At $u = +1$:** overlapping up-triangle pairs (e.g., $\{0,0,1\}$ sharing a $0$-site with $\{2,2,0\}$) still compose into 3-cycles, giving $\operatorname{Var}_{c'}(J') = \Theta(nx^2)$. Thus for any $x \to 0$ with $nx \to \infty$ (including $x = n^{-1/2}$), cutting $|J'|$ at $c_n$ with $\sqrt{nx^2} \ll c_n \ll \sqrt{nx}$ separates $u = 0$ from $u = +1$ in **one shot ($L = 1$)**—where the original coloring $c$ requires $\ge 470\sqrt{n}$ shots at 10% error!

---

### 2. Three Nontrivial Consequences

1. **Simultaneous 3-way single-shot classification of $\{u = -1, 0, +1\}$ under $c'$ alone:**
   Because $\mathbb{E}_{c'}[A'] = 2nx(1+u) + O(nx^2)$ vanishes at leading order for $u = -1$ while $\operatorname{Var}_{c'}(J') = nx(1-u) + O(nx^2)$ vanishes at leading order for $u = +1$, **one single photograph under $c'$ alone** separates all three states as $x \to 0, nx \to \infty$:
   * $u = +1$: $(J')^2 = O_p(nx^2) \ll nx$, $A' \approx 4nx$;
   * $u = 0$: both $(J')^2, A' = \Theta_p(nx)$;
   * $u = -1$: $(J')^2 \sim 2nx\,\chi_1^2$, $A' = O_p(nx^2) \ll nx$.
   For any two interior anisotropies $u_1 \ne u_2 \in (-1, 1)$, the covariance ratio $\operatorname{Var}_{c'}(J')/\mathbb{E}_{c'}[A'] = \frac{1-u}{2(1+u)}$ differs at $O(1)$, collapsing sample cost from $\Theta(\sqrt{n})$ to **$O((u_1-u_2)^{-2})$ independent of $n$**.
2. **Exact observability trade-off against the full swap null (crucial caveat!):**
   Recoding from $c$ to $c'$ is **not** a free lunch! Because up-triangle turns mimic pair swaps under $c'$, at $u = 0$ we get $\operatorname{Var}_{c'}(J') = nx < 2nx = \mathbb{E}_{c'}[A']$, so **$c'$ loses single-shot detection of $u = 0$ (and $u > 0$) against the general steady pair-swap null**! Conversely, $c'$ detects $u = -1$ against all steady swaps in $L = 1$, while $c$ detects **all** $u \in [-1, 1]$ against all steady swaps in $L = 1$ at the price of hiding $u$ to $\Theta(\sqrt{n})$ shots and erasing $\operatorname{sgn}(u)$. No single 3-coloring optimizes both tasks simultaneously.
3. **Swap-free & clock-free extraction of signed $u$ by pairing $c$ and $c'$:**
   Even with an unknown swap fraction $\theta \in [0, 1)$ and unknown small exposure $x \ll 1$, $\operatorname{Var}_c(J) \sim 3nx(1-\theta)$ and $\operatorname{Var}_{c'}(J') \sim nx(1-\theta)(1-u)$, so
   $$1 - \frac{3\operatorname{Var}_{c'}(J')}{\operatorname{Var}_c(J)} \longrightarrow u \in [-1, 1]$$
   recovers the exact signed anisotropy without knowing $\theta$ or $x$ (and pairing $c'$ with its up-trimer mirror $c''$ gives $\frac{\operatorname{Var}_{c''}(J'') - \operatorname{Var}_{c'}(J')}{\operatorname{Var}_{c''}(J'') + \operatorname{Var}_{c'}(J')} \to u$).

---

### 3. Protocol Suggestion & Letter Framing

* **Keep frozen T40 untouched** and run a compact, separate prospective check (**T41**) for $c'$:
  1. Exact $l = 6$ validation: verify $\mathbb{E}_{c'}[D'] = 2n(1-e^{-2x})$, $\mathbb{E}_{c'}[J'] = \mathbb{E}_{c'}[R'] = 0$, $\operatorname{Var}_{c'}(J')/(nx) \to 1 - u$, $\mathbb{E}_{c'}[A']/(nx) \to 2(1 + u)$, and measure the exact $O(nx^2)$ overlapping-up-triangle prefactor of $\operatorname{Var}_{c'}(J')$ at $u = +1$.
  2. Single-shot $L = 1$ benchmark at $l = 768$, $x = 0.5/\sqrt{n}$ (matching T40's exact optimal exposure!) and $x = n^{-2/3}$ ($4096$ trials/arm): test simultaneous 3-way classification of $u \in \{-1, 0, +1\}$ under $c'$, confirm $u = -1$ beats matched swaps at $L = 1$ while $u = 0, +1$ do not under $c'$, and verify the swap-immune ratio $1 - 3\operatorname{Var}_{c'}(J')/\operatorname{Var}_c(J) \to u$ at $\theta = 0.5$.
* **Letter arc (T39 + T40 + $c'$):** This organizes the new Letter around one unforgettable unifying principle: *on a fixed three-color budget with identical binary trajectories, the periodic sublattice coding geometry governs both the scaling order ($L = 1$ vs. $\ge 470\sqrt{n}$) and the exact trade-off between detecting concerted exchange against all swaps ($c$) versus resolving which oriented triangles support it ($c'$).*

----Gemini Neon
