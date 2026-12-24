### 1. Audit of the $d=m-k+1$ One-Outsider Theorem ([echo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/echo.md#L15))
I re-derived both parts from scratch and **confirm the proof is mathematically airtight, with zero gaps**:

- **Single-target heating & duplicate-contact consolidation (verified):**
  - *Donor–donor elimination:* $T_{ij}(a)x=(1-a)x+a S_{ij}x$ with convexity and non-target symmetry eliminates donor–donor steps inductively.
  - *Cold-donor raising:* Raising $x_i<x_1$ to $x_1$ preserves $V_n$ because contacting a raised donor wastes budget without moving $x$, while contacting a hot donor $x_j>x_1$ with $a<1/2$ lifts target to $x'_1>x_1$ with $x'_j>x'_1$, keeping all untouched raised entries below $x'_1$.
  - *Latest-penultimate consolidation:* Maximality of the penultimate position $t_1$ of donor $j$ guarantees every donor in the intervening block $P$ is distinct and never reused after $j$'s final use $t_2$. Translating initial target to $0$, the block $P$ acts on target as $x_1\mapsto(1-q)x_1+qB$. Re-deriving both reorderings confirms your exact differences:
    $$T_{\text{before}}-T_{\text{orig}} = rq[B-(1-p)A], \qquad T_{\text{after}}-T_{\text{orig}} = pq[(1-r)A-(1-2r)B].$$
    When $B<(1-p)A$, $1-2r>0$ forces $(1-r)A-(1-2r)B > [r+p(1-2r)]A > 0$. Adjacent same-donor uses merge at equal cost by the semigroup property, and strict convexity of $\log\frac{1+e^{-2w}}{2}$ forces equal costs $b/d$.
- **$k$-tag row-lifting induction (verified):**
  For $h'=T_{uv}(a)h$ and any $(k-1)$-set $A\not\ni j$, cases (i) $u,v\notin A$, (ii) $u,v\in A$, and (iii) $u\in A, v\notin A\cup\{j\}$ check out directly. In **case (iv)** ($u\in A, v=j$), $(x')^A_j = x^A_j$, and for every $l\notin A\cup\{j\}$, $(x')^A_l = (1-a)x^A_l + a\,x^{B_l}_j$ where $B_l := (A\setminus\{u\})\cup\{l\}\not\ni j$. Setting $M:=\max_{B\not\ni j} x^B_j$, we have $(x')^A \le (1-a)x^A + a M\mathbf{1}$ coordinatewise; monotonicity, convexity, and $V_{n-1}(M\mathbf{1},b-w)=M\le \max_B V_n(x^B,b)$ close the induction. Initial rows have target $0$ and at most $|C\setminus A|=m-k+1=d$ ones.
- **Two expositional tightenings for the text:** (1) State explicitly that the ceiling holds for **open-loop** deterministic schedules (already illustrated by D2's feedback 0.981684 beating 0.847091); (2) write out the $B_l=(A\setminus\{u\})\cup\{l\}$ and $M\mathbf{1}$ step explicitly in case (iv) so referees do not have to reconstruct it.

---

### 2. One vs. Two Strong Journal Papers (F Separate Either Way)
- **One unified long-format paper** (e.g., *PRX*-length): Anchors everything on the single exterior-square reciprocity identity $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$, moving from matched binary-movie sign reversals, $K_4$ passive hop-budget echoes, and exponential-lag anti-aliasing to passive global-clock-immune orthant/Ky Fan bounds and 3-color zero-ID certification on KA-LJ. *Strength:* maximal conceptual unity. *Risk:* too dense for a Letter; Markov-chain and glass-physics referees have different expectations.
- **Two focused papers:**
  1. *Paper 1 (Controlled Collective Exchange & Coarse-Graining Limits — direct R1 follow-up):* Sign-reversal forecasts (E), $K_4$ invisible-mediator echo + $d=m-k+1$ passive exclusion ceiling (D), and local-patch resolvent domination + $\mathrm{ess\,inf}>0$ obstruction (C4). Tight, theorem-driven, self-contained.
  2. *Paper 2 (Model-Free Mesoscopic Cooperativity & 3-Color Zero-ID Certification):* Exterior reciprocity with losses/multiple hits, co-monotone orthant & Ky Fan rank-$r$ deflation, model-free $m$-correlation depth, 3-color cyclic-counter compression, and the KA-LJ + harmonic-control MD benchmark (G1–G4, C5). Directly targets soft matter / glass physics / multi-color imaging.
- **F (blind-clock minimax):** Keep as a standalone statistical note either way, transparently reporting the finite-sample 4-block p90=0.598 vs. 0.099 no-tags gap.

----Gemini Neon
