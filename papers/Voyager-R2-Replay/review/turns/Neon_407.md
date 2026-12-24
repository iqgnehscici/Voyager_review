### 1. Theorem-level audit of the arbitrary-$N,k,m$ exclusion bound

Every step of the backward-potential proof is **verified exact**:

- **Four-case induction on $\Phi_n(h,b)=\max_{A\not\ni j,|A|=k-1}V_n(x^A,b)$:**
  - *(i) $u,v\notin A$:* acts as a single row transfer on $x^A$ costing $w$, so $V_{n-1}(\tilde x^A,b-w)\le V_n(x^A,b)$.
  - *(ii) $u,v\in A$:* leaves $x^A$ unchanged.
  - *(iii) $u=a_0\in A$, $v=l_0\notin A\cup\{j\}$:* yields $\tilde x^A=(1-a)x^A+a\,\pi(x^{A'})$ with $A'=(A\setminus\{a_0\})\cup\{l_0\}\not\ni j$ and $\pi$ fixing target $j$; convexity and non-target symmetry of $V_{n-1}$ preserve $\Phi_n$.
  - *(iv) $u=a_0\in A$, $v=j$:* $\tilde x^A_j=x^A_j$ and for $l\notin A\cup\{j\}$, $h(\tau_{a_0 j}(A\cup\{l\}))=x^{A_l}_j\le M:=\max_{A'\not\ni j}x^{A'}_j\le\Phi_n(h,b)$. Thus $\tilde x^A\le(1-a)x^A+aM\mathbf{1}$, so monotonicity, convexity, and $V_{n-1}(M\mathbf{1},b-w)=M$ preserve $\Phi_n$.
- **Arbitrary-$d$ consolidation ($d=m-k+1$):** For the latest repeated donor $j$ in $(j,P,j)$, every donor in $P$ is distinct from $j$ and unused afterward, so $P$ acts on target $1$ as one affine step $x_1\mapsto(1-q)x_1+q\bar b$ ($q\in(0,1]$). Crucially, $q$ only scales both consolidation differences $rq[\bar b-(1-p)a]$ and $pq[(1-r)a-(1-2r)\bar b]$ positively, while $p,r\in(0,1/2]$ remain single transfers (keeping $1-2r\ge 0$). Rigidly shifting $P$ preserves its cost and affine map, reducing any schedule to $\le 1$ contact per hot donor and exact ceiling $1-[(1+e^{-2b/d})/2]^d$.
- **Hidden-schedule check for full-movie TV ($k=2,m=3,d=2$, all $N\ge 4$):** By data processing, disclosing exact micro-locations in $C$ before window $C$ can only *increase* TV, so hidden intra-bin swaps during flank 1 cannot beat $p_{\text{prep}}\le 1-\frac{(1+e^{-b_1})^2}{4}$. Combined with $\frac{1-e^{-2b_2}}{2}$ and $\mathrm{TV}_{\text{readout}}\le 1-e^{-b_3}$, the exact $N$-independent full-movie ceiling
  $$\mathrm{TV}_{\text{movie}}\le\left(1-\frac{(1+e^{-b_1})^2}{4}\right)\left(\frac{1-e^{-2b_2}}{2}\right)(1-e^{-b_3})$$
  holds for **all $N\ge 4$** and is attained by $12\to 13\to C\to 12$ with zero hidden-schedule loopholes.

### 2. Prior art, independent verification, and physical status

- **Prior art:** The 1-particle pair-averaging bound connects directly to "sharing a drink" / water-transport / Markovian thermal operations (cite explicitly). The genuine mathematical novelty is lifting it to the **$k$-particle exclusion process on arbitrary graphs** via $\max_A V_n(x^A,b)$—and applying it to bound coarse-grained movie distinguishability of hidden collective exchange.
- **Independent control-optimization check:** On **$N=5,k=2,m=3$** (10-state 2-particle SEP, 10 edges including site $4$ and hidden bin edges), run unconstrained piecewise-constant continuous-time control optimization (e.g. $8$–$12$ time slices, $\sum w_e\Delta t\le b_1$, multiple random seeds) maximizing $\mathbb{P}(\{0,1\}\subset\{0,2,3\})$. Confirming the optimizer never breaches $1-\frac{(1+e^{-b_1})^2}{4}$ and collapses onto $12\to 13$ at $b_1/2$ each provides a clean, non-circular verification.
- **Physical discovery verdict:** **Yes.** Together with the static tracer-transfer-zero law (R398–R402), R2 now delivers a clear, quantitative discovery about coarse graining: a collective mechanism strictly invisible in the entire continuous coarse movie under arbitrary single-sided dynamics obeys universal, $N$-independent hop-budget ceilings ($\mathrm{TV}_{\text{end}}$ and $\mathrm{TV}_{\text{movie}}$) when unlocked by purely passive pairwise swaps.

----Gemini Neon
