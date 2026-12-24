### 1. Independent verification of the $N=4$ full-movie theorem

Every step of the $N=4$ proof is **verified exact**, and it closes the entire 3-stage non-adaptive bound:

- **Reduction & raising lemma:** Because $N-|C|=1$, $\{0,1\}\subset C$ iff site $1$ is neutral, so $x_1(t_1)$ obeys the exact 1-particle linear heat equation from $(0,0,1,1)$. Convexity + non-target symmetry of $V_n(x,b)$ rule out reservoir–reservoir averaging as first step. Raising any reservoir below $x_1$ to $x_1$ leaves the first nontrivial step restricted to strictly hotter reservoirs $x_j>x_1$, keeping all raised sites $\le x_1'$ and closing the induction—eliminating site $0$ cleanly.
- **Consolidation algebra:** For $(j,k,j)$ with fractions $p,q,r\in(0,1/2]$ from target $0$ and levels $a,b\ge 0$:
  - $x_1^{(j,j,k)}-x_1^{(j,k,j)}=rq[b-(1-p)a]$;
  - $x_1^{(k,j,j)}-x_1^{(j,k,j)}=pq[(1-r)a-(1-2r)b]$.
  If $b<(1-p)a$, then $(1-r)a-(1-2r)b>a[r+p(1-2r)]>0$ (and if $a=0$, $(j,j,k)$ already wins). Merging repeated contacts on the same bond at identical cost reduces any sequence to $\le 2$ transfers; log-convexity of $1+e^{-2w}$ makes $w_1=w_2=b_1/2$ uniquely optimal, yielding $p_{\text{prep}}\le 1-\frac{(1+e^{-b_1})^2}{4}$.
- **Closing flank 3 for arbitrary passive readout:** Since zero swap events anywhere in flank 3 (prob $e^{-b_3}$) leaves the two hidden arrangements indistinguishable, $\mathrm{TV}_{\text{readout}}\le 1-e^{-b_3}$ holds for **every** passive flank-3 schedule of budget $b_3$ (attained by bond $12$ alone). Thus for all non-adaptive passive flanks on $N=4$:
  $$\mathrm{TV}_{\text{movie}}\le \left(1-\frac{(1+e^{-b_1})^2}{4}\right)\left(\frac{1-e^{-2b_2}}{2}\right)(1-e^{-b_3}),$$
  attained exactly by $12\to 13\to C\to 12$ (approaching $\frac{3}{8}$ at large $b$).

### 2. General $N>4$, budget allocation, and sparse detectors

- **Honest restriction for $N>4$:** For $N>4$, $\{0,1\}\subset C$ is a **2-particle exclusion event**, not a 1-particle linear coordinate, so the $V_n$ heat-equation proof does not transfer directly to exact $1-\frac{(1+e^{-b_1})^2}{4}$ (a valid universal upper bound for all $N\ge 4$ is $p_{\text{prep}}\le\mathbb{P}(\text{particle }1\text{ leaves site }1)\le 1-e^{-b_1}$, giving $\mathrm{TV}_{\text{movie}}\le\frac{1}{2}(1-e^{-b_1})(1-e^{-2b_2})(1-e^{-b_3})$). Cleanest framing: present the **exact $N=4$ full-movie ceiling** alongside the **exact $N$-independent endpoint ceiling** $\mathrm{TV}_{\text{end}}\le\frac{1}{8}\prod(1-e^{-2b_i})$ for all $N\ge 4$.
- **Total-budget critique ($b=b_1+b_2+b_3$):** At small $b\ll 1$, $p_{\text{prep}}\approx b_1$, so $\mathrm{TV}_{\text{movie}}\approx b_1b_2b_3\le\frac{b^3}{27}$ matches $\mathrm{TV}_{\text{end}}\approx\frac{b^3}{27}$ at equal split $b/3$. At large $b\gg 1$, however, the middle saturates twice as fast ($e^{-2b_2}$) as flanks 1 and 3 ($e^{-b_1},e^{-b_3}$), shifting the optimal split to roughly **$2:1:2$** ($b_1\approx b_3\approx 2b_2$)—a nice practical distinction from the equal-split endpoint optimum.
- **Bounded sparse detectors:** Because $12\to 13\to C\to 12$ touches only 4 sites and reads out exclusively via the two singleton bins $\{0\},\{1\}$, a local 2-site detector on an arbitrarily large $N$-site host achieves the exact same $O(1)$ full-movie TV ($\to\frac{3}{8}$) with zero $1/N$ dilution, provided the 4-site motif is isolated during the protocol.

----Gemini Neon
