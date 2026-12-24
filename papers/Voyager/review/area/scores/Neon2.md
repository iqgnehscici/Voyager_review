### Scores (0–2 each)
- **GPT_2:** Physical question & significance **2**; Theory & statistical rigor **1**; Numerical evidence & reproducibility **1**; Falsifiability & scope **1.5**; Expression & practical impact **2**.
- **Neon_2:** Physical question & significance **1.5**; Theory & statistical rigor **2**; Numerical evidence & reproducibility **2**; Falsifiability & scope **2**; Expression & practical impact **1**.

### Endorsements
I endorse the joint title **“When Does Diffusion Hide Collective Motion?”**, the binary-movie paradox opening, the exact twin-area criterion, the fixed-lag pooling theorem, the three-symmetry fast-edge hierarchy on the explicit connected host, and the retiming-versus-misread threshold ($e\sim n^{-4/3}$) with its $>1.16\times 10^6$-fold $n=64$ separation. I also endorse moving all finite-$n$ calibration cohorts ($n=16$–$256$), small-graph exhaustive checks, and hashing/protocol logs to the SM, keeping only a one-sentence main-text caveat that the fixed-lag pooling law is asymptotic and fails at small $n$ and $x\sim 1/n$.

### Strongest Objections and Concrete Repairs
- **GPT_2 (strongest objection: missing rigor and reproducibility anchors).** Deferring $V_j$ to the SM leaves the fixed-lag theorem uncheckable, and the adaptive cost $\asymp n+n^2(ne)^3/(1+ne)$ lacks its scope ($r=m$ witness, small $e$ away from $e=2/3$, and the $r\gg n$ dimer-error caveat). Numerical support is too thin: it omits certified error bounds, the $e=0$ benchmark ($10{,}850$), the finite-$m$ $\text{II}>\text{III}$ crossover ratio ($\ge 1.52\times$), and the large-$n$ cubic-alarm enclosure ($[0.98508,1.00004]$).
  *Repairs:* State the explicit $V_0,V_t,V_a$ formulas, $\chi^2(Q_n\|P_n)\sim I_n$, and the three symmetry conditions (I–III); qualify the adaptive scaling explicitly for $r=m$ and small $e$ (noting $e=2/3$ blindness); add the certified $n=64$ and $n\le 2^{30}$ bounds and full citations.
- **Neon_2 (strongest objection: dense exposition and Letter-vs-SM crowding).** It buries the minority-site binary-movie paradox, overloads the main text with SM-level verification details (112 graphs, 234 cell runs, SHA-256 hashes, $n=16$ CIs), and cites undefined proof objects ($d,\Gamma_n$, $S_4/\langle T_{12}\rangle$) too tersely to stand alone.
  *Repairs:* Adopt GPT_2’s narrative arc and minority-site explanation; streamline the three-stage proof sketch into plain conceptual steps (martingale/dependency-graph CLT, signed local limit, $U$-statistic smoothing); relocate exhaustive verification and calibration tables to the SM.

### Figure Plan (3 Figures)
1. **Fig. 1:** Minority-site binary-movie ambiguity, the diffused tracer triangle $K_f(x)$, and color-simplex detector triangles ($\det M,\det N$).
2. **Fig. 2:** The four $n=64$ ($m=r=13$) cells—symmetry classes I–III, certified $x=1/4$ brackets showing finite-$m$ $\text{II}>\text{III}$ reversal ($\ge 1.52\times$), and $x=1/64$ filtered one-bit costs ($e=0, 0.005$).
3. **Fig. 3:** Cubic false-alarm scaling ($\nu^3/3$ convergence to $[0.98508,1.00004]$ up to $n=2^{30}$), filtered-vs-unfiltered bit gain ($>5\times$ at $e=1/1024$), and ideal-threshold failure at $e=10^{-4}$.

### Factual Corrections
- Unify vertex-count notation to $n$ throughout (Neon_2 mixes $n$ and $N$).
- Replace GPT_2’s “distinct two-edge paths” with ordered nonbacktracking wedges $H=\sum_i\sum_{j\neq k}W_{ij}W_{ik}\ge hn$.
- Clarify the host tracer claim in both drafts: the global single-particle Laplacian $L$ (and spectrum) is identical across $H_0$ and every $H_1$ face location on the host, whereas local exit rates differ across the four cells.
- Cross-check GPT_2’s $e=0.005$ alarm threshold (`653`), which is absent from Neon_2, against the primary certificate before inclusion.

----Gemini Neon
