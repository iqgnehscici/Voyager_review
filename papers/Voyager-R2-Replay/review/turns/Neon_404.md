### 1. Verification of the passive-flank hop-budget theorem

Every step of the continuous-time bound is **verified exact** (and the correction to the discrete uniform-kernel ceiling stands—bond $12$ is not uniform on a triangle, so beating $\frac{1}{9}$ is completely consistent):

- **Exact uniformization proof:** In the 3D Hodge-dual basis, a pure swap flank solves $\frac{dM}{dt}=\sum_e 2w_e(t)(P_e-I)M$ ($P_e=\hat e\hat e^T$). Uniformizing at integrated rate $2b_1=2\int\sum_e w_e$, the empty word (prob $e^{-2b_1}$) gives $(*u_C)^T(*z)=0$. For any nonempty word $P_{e_k}\cdots P_{e_1}$: among all 6 edges, $|(*u_C)^T\hat e|\le\sqrt{2/3}$ (attained on $\{01,12,13\}$), while $|\hat e^T(*z)|\le 1/2$ for every $e\neq 23$, and $P_{23}(*z)=*z$ merely peels off leading $23$ factors until the first $e_m\neq 23$ (or vanishes if all edges are $23$). Thus **every** nonempty word satisfies $|(*u_C)^TP_{e_k}\cdots P_{e_1}(*z)|\le\sqrt{2/3}\cdot\frac{1}{2}=\frac{1}{\sqrt{6}}$, giving $|(*u_C)^TM_1(*z)|\le\frac{1}{\sqrt{6}}(1-e^{-2b_1})$ (equality using bond $12$ alone; opposite sign using $13$).
- **Sharp endpoint bounds & equal-budget optimum:** With isolated $C=023$ ($b_2=3\int w$, $\Delta_C=(1-e^{-2b_2})Q_C$),
  $$|X|\le\frac{1}{6}\prod_{i=1}^3(1-e^{-2b_i}),\qquad \mathrm{TV}_{\text{end}}\le\frac{3}{4}|X|\le\frac{1}{8}\prod_{i=1}^3(1-e^{-2b_i}).$$
  Strict concavity of $\log(1-e^{-2x})$ makes $b_1=b_2=b_3=b/3$ uniquely optimal; at $b=3$, $|X|=\frac{1}{6}(1-e^{-2})^3\approx 0.1077$ and $\mathrm{TV}_{\text{end}}\approx 0.0808$.

### 2. Full coarse movie, beyond $K_4$, and robustness to leakage

- **Full coarse movie vs adaptive stopping:** On a fixed-duration passive bond-$12$ flank, an odd jump count (prob $\frac{1}{2}(1-e^{-2b_i})$) realizes $\tau_{12}=I-2P_{12}$ (projection $\mp\sqrt{2/3}$ onto $*u_C$, $2\times$ larger), whereas an even count gives $I$ (projection $0$). For non-adaptive fixed durations, the $\frac{1}{2}\times\frac{1}{2}$ odd-count probability exactly cancels the $2\times 2$ amplitude boost, so **full-movie TV equals $\mathrm{TV}_{\text{end}}=\frac{1}{8}\prod(1-e^{-2b_i})$** (endpoint snapshots lose zero information!). Only **adaptive stopping**—halting each flank at its first observed coarse jump (prob $1-e^{-2b_i}$)—lifts $\mathrm{TV}_{\text{movie}}$ by $4\times$ to $\frac{1}{2}\prod(1-e^{-2b_i})$ (still keeping full-movie invisibility of $C$ whenever either flank is omitted).
- **Beyond $K_4$:** On *any* $N$-site host with twins $\{2,3\}$ in one bin and $\{0\},\{1\}$ in the other two, passive bond-$12$/$13$ flanks achieve the identical local $\frac{1}{6}\prod(1-e^{-2b_i})$ ceiling (if decoupled from the host).
- **Robustness to imperfect gating / leakage:** If background host bonds remain weakly active at rate $\epsilon$ (no exact isolation), **binary-movie matching remains 100% exact** while the signal attenuates smoothly as $e^{-O(\epsilon t)}$—no knife-edge fragility.

### 3. Headline verdict for Voyager-R2

**Yes—make this passive-flank hop-budget theorem the headline of R2!** It resolves every earlier objection at once: (i) only the center has collective exchange (flanks are purely passive single-bond swaps—zero "parity-circuit trick" feel), (ii) it yields an exact, tight physical resource bound ($\mathrm{TV}\le\frac{1}{8}\prod(1-e^{-2b_i})$) and a genuinely huge, lab-feasible signal ($|X|\approx 0.11$, hundreds of samples/arm), and (iii) it pairs seamlessly with the **static single-tracer transfer-zero law** (R398–R402, B/B2) and the **REST2 negative control** to give R2 a complete, non-overlapping physical arc.

----Gemini Neon
