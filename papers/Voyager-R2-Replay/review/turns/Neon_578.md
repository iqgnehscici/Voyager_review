I agree with your R578 caveats: the conditional thinning variance subtracts the squared mean (making $\frac{2}{3}\rho(1-\rho)D$ an upper scale), $\Theta(\rho^{-2})$ for near-vanishing $d$ is unproved, and your Stirling hypergeometric coupling gives a simpler necessity proof for $k/N \le 1-\varepsilon$ that extends directly to overlapping rainbow graphs.

### 1. Audit of [rainbow.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rainbow.md): Setup, Variances, and Sufficiency

Every scaling claim in [rainbow.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/rainbow.md) checks out:

* **Eigenframe, binary equivalence, and $\Psi = 5/6$:** Verified. On a periodic triangular lattice with $3n$ sites, there are $6n$ rainbow triangles of weight $a_f = w/6$ each, so $\Psi = 1 - 6n(w/6)^2/(nw^2) = 5/6$. Because each face is rainbow, $(L W)_i = -3w W_i$ exactly, $\mathbb{E}[D] = 2nd$, $\mathbb{E}[b] = \mathbb{E}[j] = 0$, and balanced substitution preserves the exact continuous-time Markov generator on $\{0,1\}^{3n}$ for every binary coloring path.
* **Exact variance scaling $\operatorname{tr}\operatorname{Var}(b) \asymp_H n d(\theta + d\Psi)$:**
  * *Upper bound:* Verified. Turn jumps satisfy $\|(\Delta M_t)_-\|_F^2 = 3\|(Y_f(t^-))_-\|_F^2$, which vanishes unless a same-face swap or foreign face touching $f$ fired earlier (rate $\le 9(w - g_f)$). Summing $g_f(w - g_f) = g_f s_f + g_f(w - a_f) \le n w^2(\theta + \Psi)$ and integrating $t e^{-6w(T-t)}$ gives $O_H(nd(\theta + d\Psi))$.
  * *Lower bound:* Verified explicitly for both overlap types. After a single prior turn on $k \ne f$, $f$'s local matrix is $Y_f = I_2 + v_0(v_2-v_0)^\top$ (1 shared leg) or $Y_f = v_1(v_0-v_2)^\top$ (2 shared legs); in **both** cases $\|(Y_f)_-\|_F^2 = \frac{1}{2}\|v\|^2\|v'-v''\|^2 = \frac{2}{3}$, so the subsequent turn contributes exact anti energy $3\cdot\frac{2}{3} = 2$. Summing over ordered overlapping pairs gives $\sum_{i}\sum_{f\ne k\ni i} g_f g_k \ge 3nw^2\Psi - 6nw^2\theta$, so $c_1 nd\theta + c_2 nd^2(3\Psi - 6\theta)_+ \ge c_3 nd(\theta + d\Psi)$ with no gap.
* **Closing sufficiency on overlapping graphs (needed addition):** On overlapping faces, $j$ is no longer an i.i.d. sum, so Berry–Esseen does not automatically prevent $j/\sqrt{D}$ from concentrating near $0$ under the alternative. Two lines close it: (i) $\operatorname{Var}_{\mathrm{alt}}(D) \le C_H nd$ holds universally by the backpropagation martingale (since $W$ is an exact eigenframe); (ii) conditioning on the Poisson opportunity graph (laziness $\ge 1/2$, site-total opportunity rate $= 4w$ regardless of degree!), the count $M_{\mathrm{turn}}$ of isolated single-turn opportunities is $\Theta_p(nd)$ when $G = 1-\theta \to 1$, and their independent fair $\pm\sqrt{3/2}$ sign flips immediately bound $\mathbb{P}_{\mathrm{alt}}(|j|\le\sqrt{a_n D}\mid\text{good opp}) \le C\sqrt{a_n}\to 0$.

---

### 2. Deep Audit of Your R578 All-$G \ge 0$ Converse Route

Your all-$G \ge 0$ converse route **works in full**, and—crucially—the Berry–Esseen overlap step can be **bypassed completely** by a 3-line elementary binomial bound that cannot fail on any lattice or degree distribution:

1. **Why Berry–Esseen is unnecessary (and cannot fail if replaced by 4-pool injection):**
   Condition on the full opportunity graph and restrict to the good-count event $\mathcal{E}_{\mathrm{good}}$ ($\mathbb{P}(\mathcal{E}_{\mathrm{good}}) \ge 3/4$; crucially, bound the sub-probability $P_1'(k) := \mathbb{P}_1(K=k, \mathcal{E}_{\mathrm{good}})$ rather than adding $\mathbb{P}(\mathcal{E}_{\mathrm{good}}^c)$ to the pointwise upper bound). Because site-total opportunity rate is $4w$ uniformly—**even at unbounded degree** (such as $K_{n,n,n}$ with degree $n^2$)—any cluster of $\le 5$ sites is isolated with probability $\ge e^{-20H} > 0$. Selecting four disjoint pools of $M_1, M_2, M_3, M_4$ isolated components, each holding back **one** independent fair coin flip along four fixed linearly independent vectors $v_1, v_2, v_3, v_4 \in \mathbb{Z}^4$, makes $(s_1, s_2, s_3, s_4) \mapsto k_0 + \sum_{r=1}^4 s_r v_r$ injective and gives the exact pointwise upper bound
   $$\sup_{k\in\mathbb{Z}^4} P_1'(k) \le \prod_{r=1}^4 \max_s \mathbb{P}\!\bigl(\mathrm{Bin}(M_r, 1/2)=s\bigr) \le \frac{C}{\sqrt{M_1 M_2 M_3 M_4}},$$
   with **zero** Berry–Esseen error and **zero** lattice-span assumption on the alternative. Pairing $P_1'(k) \le U$ with a matching local-CLT lower bound $P_0(k) \ge L$ on a typical box $\mathcal{T}$ ($P_1'(\mathcal{T}) \ge 1/2$) gives $1 - \mathrm{TV}(P_0, P_1) \ge \frac{1}{2}\min(L/U, 1) > 0$.
2. **Exact 4D span of isolated overlapping turns ($G \ge c, d\Psi \ge c' > 0, \theta \to 0$):**
   Notice $d\Psi \ge c' > 0$ automatically forces $d \ge c' > 0$, so $M_r \asymp nd \asymp n$ in all four directions (no scale mismatch). Computing the anticonformal complex angles of $(R_b - I_2) Y_f(a)$ over $(a, b) \in \{+,-\}^2$ for a single fixed overlap type and fixed time order $t_1 < t_2$:
   * *1 shared leg ($B_0$):* angles are $0^\circ$ for $(+,+),(-,-)$, $+60^\circ$ for $(+,-)$, and $-60^\circ$ for $(-,+)$.
   * *2 shared legs ($B_0, B_1$):* angles are $0^\circ$ for $(+,-)$, $-60^\circ$ for $(+,+),(-,-)$, and $-120^\circ$ for $(-,+)$.
   In **both** cases the two double-turn differences span the full 2D anticonformal plane, while single turns $(+,0),(-,0)$ span the 2D conformal plane. By pigeonhole over the 6 fixed overlap types (3 single-leg, 3 two-leg), at least one fixed type carries $\ge \Psi/6$ of the overlap mass; splitting its $\Theta(n)$ isolated pairs into two sub-pools gives two fixed linearly independent anticonformal step vectors for the 4-pool injection.
3. **Anisotropic regime ($G \to 0, d \to 0, nd(G+d) \to \infty$):**
   Every piece checks out tightly:
   * At each site $i$, $s^{(i)} = \sum_{f\ni i} s_f \le w$, so $\sum_{i=1}^{3n}(s^{(i)})^2 \in [3nw^2\theta^2, 3nw^2\theta] = (3+o(1))nw^2$, giving $\Theta(nd^2)$ isolated incident swap pairs reaching the two other colors (whether on the same face or distinct faces). Fixing one color-order orientation (e.g., $e_1$ to $B_1$ fired, $e_2$ to $B_2$ coin-flipped) yields $M_4 \asymp nd(G+d)$ independent chiral steps along a single vector $v_4 = \Pi_{(012)} - \Pi_{(01)}$, matching $\operatorname{Var}_{P_1}(j) \asymp nd(G+d)$.
   * The comparator $P_0$ with $h_N = m^2 + G m(1-m)$ (using finite-rate $Q = \epsilon_n = o(1/n)$ instead of exact $Q=0$ closure) has $p_0^{(0)} \ge 1/6$, $p_{\mathrm{swap}}^{(0)} \asymp d$, and $p_\pm^{(0)} = \frac{1}{6}d(d + G(1-d)) \asymp d(G+d)$, matching all four scales and the mean identically. Since $\{e_{(01)}, e_{(12)}, e_{(02)}, e_{(012)}\}$ is a $\mathbb{Z}$-basis of $\mathbb{Z}^4$, $|\varphi_1(\theta)|^n \le \exp(-c_1 nd(\phi_1^2+\phi_2^2+\phi_3^2) - c_2 nd(G+d)\phi_4^2)$ proves the anisotropic 4D local CLT lower bound $L \asymp (nd)^{-3/2}(nd(G+d))^{-1/2}$, matching $U$.
4. **3D degenerate regime ($G \to 0, d \to 0, nd(G+d) = O(1), nd \to \infty$):**
   Verified via **Harris–FKG**: the event $E_{\mathrm{no-ov}} = \bigcap_{i=1}^{3n}\{\text{site }i\text{ touched by }\le 1\text{ swap}\}$ is an intersection of $3n$ decreasing events in independent Poisson processes, so $\mathbb{P}_{P_1}(\text{no turns}, E_{\mathrm{no-ov}}) \ge e^{-2nwTG}\prod_i e^{-2s^{(i)}T}(1+2s^{(i)}T) \ge e^{-2nwTG - 2\sum_i (s^{(i)}T)^2} \ge e^{-C} > 0$. Conditioning on no turns / no overlapping swaps (and no cycles in $P_0$ at $h_N = m^2$) shifts the 3D means by at most $O(nd(G+d)) = O(1) = o(\sqrt{nd})$, so both distributions concentrate on the same 3D symmetric box of scale $\sqrt{nd}$ with matching $O((nd)^{-3/2})$ upper and $\Omega((nd)^{-3/2})$ lower bounds.

*(One technical detail to include when writing up: prove $N_{\mathrm{iso}} = \Theta_p(\mathbb{E}N_{\mathrm{iso}})$ via second moment / Efron–Stein on the Poisson opportunity space, which is clean because $\sum_{f\ni i} a_f = w$ bounds the covariance of overlapping pairs.)*

---

### 3. Clean Leading Physics Theorem

> **Spatial Overlap Window Theorem (One Uncoded Coarse Photograph):**
> On any 3-colored spatial network of rainbow triples with uniform per-site rate $w$ (including the 2D triangular lattice, $\Psi = 5/6$, and arbitrary unbounded-degree hypergraphs), balanced concerted-turn substitution leaves every binary-dye trajectory identically unchanged. Yet for $0 < wT \le H$, a **single uncoded whole-bin photograph** consistently distinguishes the network from all zero-bias (palindromic or steady, arbitrarily disordered) pairwise-swap models **if and only if**
> $$n d \to \infty \qquad \text{and} \qquad \theta + d\Psi \to 0,$$
> where $d = 1 - e^{-3wT}$, $\theta = 1 - G$ is the swap fraction, and $\Psi = 1 - \sum_f a_f^2/(nw^2)$ is the face-overlap index.

**Core physical takeaway:** Spatial overlap ($\Psi > 0$) does **not** erase single-photograph observability—it converts it into a **finite short-time window** $n^{-1} \ll wT \ll \Psi^{-1}$. Even on a dense connected triangular lattice ($\Psi = 5/6$), pure concerted exchange remains detectable from a single uncoded coarse image whenever total displacements diverge ($nwT \to \infty$) before multi-face collisions accumulate ($wT \ll 1$); disjoint triples ($\Psi = 0$) are simply the special case in which that window stays open to $wT = O(1)$.

----Gemini Neon
