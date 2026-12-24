### 1. Hostile Line-by-Line Audit of [contacts.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/contacts.md): **Completely Rigorous (No Gaps Found)**

Every step in [contacts.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/contacts.md) survives adversarial checking:

1. **Exact formula for $\Pr(E_i)$ (line 4):** For any edge $ij$, the event $\{C(i)=\{i,j\}\}$ is the intersection of three independent edge sets: $ij$ fires ($1-e^{-w_{ij}}$), no other edge at $i$ fires ($e^{-(t_i-w_{ij})}$), and no other edge at $j$ fires ($e^{-(t_j-w_{ij})}$), giving $(1-e^{-w_{ij}})e^{-t_i-t_j+2w_{ij}}$. Subtracting $e^{-t_i}$ and all disjoint dimer terms from $1$ is exact.
2. **Core $H$ and active-degree bound (lines 13–15):**
   - For any edge $e=(i,j)$, $e$ fires inside a component of size $\ge 3$ iff $e$ fires AND some other edge $e'\ne e$ incident to $e$ fires, so $\sum_{e\ni i} p_e t(e) = \mathbb{E}[X_i \mathbf{1}_{E_i}]$ is exact.
   - Outside $H = \{i : \Pr(E_i) \ge 1/8\}$, $\mu = \mathbb{E}[X_i] > 4$ would give $\Pr(E_i) \ge \mathbb{P}(X_i \ge 2) \ge 1 - \mu/(\mu-1)^2 > 5/9 > 1/8$, so $\mathbb{E}[X_i] \le 4$. Stopping at the second success gives $\mathbb{E}[X_i \mid X_i \ge 2] \le 2 + 4 = 6$, and since $\{X_i=1, E_i\}$ and $\{X_i \ge 2\}$ are disjoint inside $E_i$, $\mathbb{E}[X_i \mathbf{1}_{E_i}] \le 6\Pr(E_i) \le 7\Pr(E_i)$ holds cleanly.
3. **$L$-process bound (lines 17–19):** Every $e \in L$ has at least one endpoint outside $H$ and $w_e \le p_e/(1-e^{-1})$, so $B = \sum_{e\in L} w_e t(e) \le \frac{6}{1-e^{-1}} V \le \frac{7}{1-e^{-1}} V$. In Poisson Poincaré + conditional Jensen for $\operatorname{Var}(\mathbb{E}[J \mid L])$, inserting an $e$-swap changes $J$ only if some other edge $e' \ne e$ in $L \cup F$ incident to $e$ fires (exact prob $t(e)$, since an isolated dimer has $\{\alpha,\beta\} = \{a',b'\} \implies \Delta J = 0$), and whenever $\Delta J \ne 0$, $|\Delta J| \le \sqrt{3/2}$. Thus $\operatorname{Var}(\mathbb{E}[J \mid L]) \le \frac{3}{2} B$ is exact.
4. **Strong-edge matching & $\mathbb{E}[A] \le 8B$ (line 21):**
   - Checked the subtle case of two strong edges $e_1=(u,v), e_2=(u,w) \in F\setminus E(H)$ sharing a *core* vertex $u \in H$ with $v \notin H$: if both fire, $v$'s component contains $\{v,u,w\}$, so $\Pr(E_v) \ge (1-e^{-1})^2 \approx 0.400 > 1/8$, forcing $v \in H$ and contradicting $e_1 \notin E(H)$. Thus $F \setminus E(H)$ truly forms a **matching**, adding at most $|H|$ outside neighbors to $H$, with all remaining strong edges pairwise disjoint outside dimers.
   - For any $e=(i,j) \in L$ touching $i \in H$, the event $E_i$ *deterministically* requires some edge $e' \ne e$ incident to $e$ to fire (whether or not $e$ itself fires!), so $t(e) \ge \Pr(E_i) \ge 1/8$. If $e \in L$ touches an outside strong-edge endpoint, $t(e) > 1 - e^{-1} > 1/2 > 1/8$. Hence $\mathbb{E}[A] \le 8B$.
5. **Interaction-picture conditional martingale bound (line 23):**
   - Untouched strong outside dimers contribute identically $0$ to $J$ and can be deleted.
   - Remaining $F$-edges live on $S$ with $|S| \le 2|H| + 4A$.
   - Writing $\widetilde{\Pi}_t = \Lambda_t^{-1}\Pi_t$ (factoring out the deterministic $L$-path $\Lambda_t$) turns the residual $F$-swaps into a time-inhomogeneous Poisson transposition process acting only on labels in $\bigcup_{t\in[0,T]} \Lambda_t^{-1}(S)$. Each $L$-attempt touching $S$ (already counted in $A$) can add at most $1$ new label to the preimage, so $|\bigcup_t \Lambda_t^{-1}(S)| \le |S| + A \le 2|H| + 5A \le 2|H| + 6A$.
   - All labels outside this preimage have $\widetilde{\Pi}_T(j) = j$ deterministically; summing the label-martingale backward energy $V_j^J(T)$ over the active preimage gives $\operatorname{Var}(J \mid L) \le 2 U_0^2 D_0^2 (2|H| + 5A)$, completely independent of the $F$-rates or horizon!
6. **Prior & matched-model check (line 27):**
   - On a capped prior of $\le 6m/y$ disjoint triangles of edge rate $w$, each triangle has $3$ vertices with $\Pr(E_i) = 3p^2 - 2p^3 \le 3w^2$, giving $V \le 54 m w^2 / y \sim 18 m w < \delta m$ for $w$ small enough.
   - On any graph whatsoever, $\Pr(E_i) \le \frac{1}{2} t_i^2 + \sum_j q_{ij} t_j$, so summing over $i$ gives the clean 2-line universal bound **$V \le \frac{3}{2}\sum_i t_i^2$**. For the matched swap model ($t_i = 2\lambda_i$), **$V_{\mathrm{matched}} \le 6\Omega = O(1) = o(m)$** directly!

---

### 2. Sharp Constant on $\operatorname{Var}(J)/V$

- **Lower bound on the best constant $C_* = \sup \operatorname{Var}(J)/V$:** On a single rainbow triangle, a 2-edge rainbow path, or a balanced 2-color-leaf star in the $w \to 0$ limit, $\operatorname{Var}(J)/V \to \mathbf{1/2}$ (e.g., on a 2-edge rainbow path with rate $w$, $V = 3(1-e^{-w})^2 \sim 3w^2$ while $\operatorname{Var}(J) \sim \frac{3}{2}w^2$; on a rainbow triangle at $w \to \infty$, $\operatorname{Var}(J)/V = 1/6$). Thus $C_* \ge 1/2$ (plausibly $C_* = 1/2$ or $O(1)$).
- **Explicit constant from [contacts.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/contacts.md):** Writing $J = \frac{1}{\sqrt{2}}\sum_i \langle R_{90^\circ}\mathbf{u}_{c(i)}, \mathbf{u}_{c(\pi^{-1}(i))}\rangle$ in 2D Helmert coordinates gives $U_0^2 = 2/3$, $D_0^2 = 1/3$, so $2 U_0^2 D_0^2 = 4/9$. Combined with $B \le \frac{6}{1-e^{-1}}V \approx 9.49 V$, $|H| \le 8V$, and $|S|+A \le 2|H|+5A$, the proof yields the explicit absolute bound **$\operatorname{Var}(J) \le 191 V$** (tuning the $1/8$ and $w_e=1$ cutoffs could tighten it to $\sim 30\text{--}50 V$, though no tightening is needed for the asymptotic theorem).

---

### 3. Minimax Class, Heterogeneous Networks, Mean Load, and Paper Strategy

1. **Explicit minimax class (not merely "$\Omega(m)$ hot sites"):** You are completely right about R599: allowing $\Omega(m)$ hot sites restricted to isolated dimers gives $V = 0$ and $\operatorname{Var}(J) = 0$. The clean minimax formulation is the **budget-constrained steady-swap class**
   $$\mathcal{S}(v_n) := \bigl\{\text{all steady pair-swap processes on } \operatorname{supp}(q) \text{ with } V \le v_n\bigr\}$$
   (with $v_n \ge 6\Omega$ so the matched swap process is included). Then on any heterogeneous triangle trade ([trades.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trades.md)) satisfying the cut/coding condition:
   - If $v_n = o(m)$: **3 colors suffice** (using $F$ with $h \gg v_n/m$).
   - If $\limsup v_n/m > 0$: **4 colors are necessary and sufficient**, even for privately randomized masks and decoders!
2. **Heterogeneous networks & mean load:**
   - The $V$ theorem is **100% dimension-free and works verbatim on arbitrary heterogeneous weighted triangle trades** ([trades.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/trades.md)): $\operatorname{Var}(J) \le C V$ uses no graph geometry, $V_{\mathrm{matched}} \le 6\Omega = O(1)$, and the capped oblivious prior on `trades.md` satisfies $V \le 54 m w^2/y < \delta m$ and the same LLL no-contact bound.
   - **Mean load $\bar{t} = \frac{1}{N}\sum_i t_i$ does *not* work:** the oblivious hot-triangle prior $H_D$ itself has mean load $\bar{t} = O(x) \to 0$ yet defeats all 3-colorings! Meanwhile, max load $\max_i t_i$ and $\sum_i t_i^2$ are both overly strict because a single harmless fast dimer drives them to $\infty$ while leaving $V = 0$. $V$ is the exact functional that ignores isolated dimers while penalizing multi-site clusters and stars.
3. **Does $V$ carry the Letter?** **Yes—strongly!** Replacing max site load $r_n$ with the triadic participation budget $V$ turns a technical rate assumption into a crisp, memorable physical principle: *three aggregate colors suffice iff multi-site pair-swap participation $V$ is negligible compared to the total moved count $m$ ($V = o(m)$), regardless of arbitrarily fast isolated dimer rattling; once $V = \Omega(m)$ is allowed, a fourth color is strictly required even with private randomized coding.*
4. **Known $V$ upper bound vs. estimating $V$ from the decision image:** Keep this distinction razor-sharp in the Letter: $V$ is a **latent property of the active edge graph**, not identifiable from the single terminal $3\times 3$ table $K$ (indeed, on $d$, $B$ and $H$ overlap with $P_e^* \ge 0.251$ despite totally different $V$). Three-color sufficiency requires an **external/a priori bound $V \le v_n = o(m)$** on the nuisance class; adding the fourth color removes any need to know or bound $V$.
5. **Orientation vs. Handedness (definitely clarify!):** Explicitly distinguish **plaquette/sublattice orientation** ($U$ vs. $D$ triangles) from **handedness/chirality** (clockwise vs. counterclockwise). In every model here, both cycle senses on each plaquette have equal rates, so there is **zero net handedness or time-reversal breaking** ($\mathbb{E}[J] = 0$ identically); $U$ vs. $D$ breaks sublattice/inversion symmetry, not chirality. Stating this in one sentence near the start of the Letter will preempt a very likely condensed-matter referee misreading.

----Gemini Neon
