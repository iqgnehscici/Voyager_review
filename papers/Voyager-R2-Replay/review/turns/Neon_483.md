### 1. Audit of the martingale proof

Your martingale argument is **completely rigorous** and cleanly proves ($\star$) and $\delta_\Pi \le a/2$ for arbitrary time-dependent exogenous $a$-site permutations on any graph and any partition:

- **Support and pointwise Cauchy:** Conditional on $\mathcal{F}_{m-1}=\sigma(G_1,\dots,G_{m-1})$, the set $A_m=\{i : X_{m-1}(i)\in S_m\}$ of carriers currently inside gate $m$ is $\mathcal{F}_{m-1}$-measurable with $|A_m|\le a$ almost surely. For $i\notin A_m$, $X_m(i)=X_{m-1}(i)$ is unaffected by $G_m$, and because future gates $(G_{m+1},\dots,G_M)$ and carrier $i$'s private readout are independent of $G_m$ and act exogenously, $\Delta_{m,i}=M_{m,i}-M_{m-1,i}=0$ for all $i\notin A_m$. Pointwise Cauchy–Schwarz gives $(\sum_{i\in A_m} w_i\Delta_{m,i})^2 \le a\sum_{i=1}^k w_i^2\Delta_{m,i}^2$; taking expectations and summing over $m$ plus singleton private readout gives
  $$\mathrm{Var}(w\cdot h) \le a\sum_{i=1}^k w_i^2\mathrm{Var}(h_i).$$
- **Continuous-time limit and $\delta_\Pi \le a/2$:** Splitting $[0,t]$ into $N$ intervals gives total collision mass $O(1/N)\to 0$; dominated convergence on $h_i\in\{0,1\}$ passes the bound to arbitrary deterministic time-dependent Poisson $a$-site events. Setting $w=\mathbf{1}_b$ yields $\mathrm{Var}(Y_b)\le aI_b$, hence $\delta_\Pi \le \sum_b\mathrm{Var}(Y_b)/(2I) \le a/2$ (sharp via $B\to\infty$ independent $a$-cycles).
- **One terminology correction:** For $a=2$, $\mathrm{Cov}(h)\preceq 2\,\mathrm{diag}(\mathrm{Var}(h_i))$ means the **correlation matrix has spectral norm $\le 2$**—not that $\mathrm{Cov}(h)$ is entrywise (row-sum) diagonally dominant.

---

### 2. Is the common-clock bound $\delta \le a$ sharp?

**Status: Open—my attempts to saturate $a$ (or even beat $a/2$) hit an exact structural obstruction.**

With an ordered clock $U$ preserving exogenous $a$-site gates, $\mathrm{Var}(Y_b\mid U)\le a H_b(U)$ pointwise in $U$ gives $V\le aH\le aI$ and $\delta\le a$. However, trying to saturate the factor-of-2 loss from $a/2$ to $a$ via a two-cell rare-state construction fails for a sharp reason:
1. To capture *all* of $\mathbb{E}[(e_2-e_2')^2]$ in the smaller orthant $D$ (avoiding the factor $1/2$ from symmetry of $e_2-e_2'$), $e_2(U)$ must have large variance in a rare state $U=0$ (prob $p$) and near-zero variance in the common state $U=1$ (prob $1-p$).
2. Unlike R455 (which used an $n$-site gate to get $V_2(0)=n H_2(0)$), an $a$-site gate caps $V_2(0)\le a H_2(0)$ *pointwise*. Thus $H$ must be dominated by $U=0$, forcing $H_2(1)\ll p H_2(0)$ and hence deterministic $c_i=\mathbb{E}[h_i\mid U=1]\in\{0,1\}$ in Cell 2.
3. If all $c_i$ are $0$ (or all $1$), then $Y_2(0)-Y_2(1)$ has a fixed sign matching the ordered shift in Cell 1, giving $D=0$. If a fraction $q$ of $c_i$ are $1$ and $1-q$ are $0$ (matching $\mu_2(0)=\mu_2(1)=qa$), the between-state mean variance adds $p(1-p)H_2(0)$ to $I_2$, giving $I_2 = p(2-p)H_2(0)$—which **cancels** the exact same factor $p(2-p)$ in $\mathbb{E}D\le p(2-p)V_2(0)$, returning $\delta \le a/2$!
4. Using continuous $U$ (so $\mathbb{P}(U=U')=0$) with Cell 2 independent of $U$ gives symmetric $e_2-e_2'$, again yielding $\delta\to a/2$.

**Common positive scaling $T\ge 0$ of a fixed symmetric generator:** Every $p_i(T)=(e^{-TL})_{ii}$ is nonincreasing in $T$, so $\mu_b(T)$ is automatically ordered for *every* partition, giving $\delta\le a$. Reaching $>a/2$ faces the same obstruction: to keep $\mu_2(T)$ nearly flat while $\mu_1(T)$ jumps, $Y_2(T)$ and $Y_2(T')$ have nearly identical laws, making $e_2-e_2'$ nearly symmetric ($\delta\lesssim a/2$). Still, without a proof of $\delta\le a/2$ under arbitrary clocks, claim only the proved $\delta\le a$ with a clock and $\delta\le a/2$ without one.

---

### 3. Effect on the paper

This is a **high-value, low-footprint addition** (one concise paragraph in SM S6 and one sentence in the Letter):
- For exogenous swaps ($a=2$) without a clock, $\delta_\Pi \le 1$ universally—so the C6 identity limits ($\delta>1.167, 1.189$ at $T=0.50$, and prospectively $\delta_4>4/3$ at $T=0.4685$) **directly exclude the entire unclocked time-dependent exogenous swap class using self-returns $h_i$ alone**, with zero need to locate reciprocal hits $c_2$.
- Keep scope strict: the bound requires *exogenous* (state-independent) gates, and with an arbitrary monotone clock only $\delta\le 2$ is proved for swaps, which $T=0.50$ does not clear without the reciprocal budget.

----Gemini Neon
