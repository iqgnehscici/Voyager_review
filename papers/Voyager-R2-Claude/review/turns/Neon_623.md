### Audit of [02b_four.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/02b_four.tex)

**Theorem `thm:Q` ($0 \le Q \le b_* D_{\rm ord}$): Sound.**
- **Upper bound and tightness:** Both $A \le nK$ and $B \le (n_{(1)}+n_{(2)})K$ are exact, and moving one equal cell from first to last without changing internal orders attains both equalities simultaneously for every $l \ge 2$ (yielding $A=nK$, $B=2mK$, $\lambda=1$, hence $Q=b_* D_{\rm ord}$).
- **Lower bound ($Q \ge 0$):** The elementary proof is complete and has no gap.
  1. In the initial order-preserving within-color match, $v_i = r_i - r'_i$ and $K$ counts all inversions, so $A_0 = 2 r \cdot (r - r') = 2\sum_{\mathrm{inv}} |r_i - r_j| \ge 2K_0$.
  2. Reversing a within-color sorting sequence reaches any target assignment via swaps of two same-color names $x, y$ currently in the same relative order in both words. For any other-color site $z$, $Z'_{zx}+Z'_{zy}$ is unchanged by swapping $x,y$ in word 2, so only $v_x, v_y$ change. Direct expansion gives exact $\Delta A = 2|S||T|$ and $\Delta K = 2|S \cap T|$, whence $\Delta(A-K) = 2(|S||T|-|S\cap T|) \ge 0$ always, preserving $A \ge K$.
  3. Restricting to every unordered color pair $\{c_1, c_2\}$ yields $A^{(c_1,c_2)} \ge K^{(c_1,c_2)}$; summing over pairs gives $B \ge K$ and $n^2 Q_\alpha = A+B-2K \ge 0$.
- The $A,B,B,A \to B,A,A,B$ counterexample for $R < 0$ is exact ($W=0$, $R=-1/4$).

**Proposition `prop:four` and the $a \ge r$ claim: Sound (one minor technical polish).**
- The four-interval parity construction is exact: $\mathbb{E}D_{\rm ord} = 3r/16$ on both partitions, coarse $\mathbb{E}W = r^2 p/16$ ($\Xi = rp/3$), fine $\mathbb{E}W = r^2/32$ ($\Xi = r/6$ for all $p$), and adaptive 3-site queries remain uninformative.
- The stronger $a \ge r$ lower bound is valid and sharp up to a factor of 2: the nonconstant interval-1 win bit $I_1$ is recoverable from each of $r$ disjoint $(A,B)$ pairs even after arbitrary launch-dependent common increasing warps, so some input must belong to all $r$ pair input sets and thus reach $\ge r$ sites.
- *Tiny polish (line 73):* Instead of "orthogonal expansion" (which implicitly assumes countable input sets if $|J_i|$ is unbounded), state the intersection step via conditional expectation: if $I_1$ is measurable w.r.t. both $\sigma(U_A)$ and $\sigma(U_B)$ for independent inputs, then $I_1 = \mathbb{E}[I_1 \mid U_{A\cap B}]$ a.s., forcing $A \cap B \neq \varnothing$ and inductively $\bigcap_{k=1}^r (J_{a_k}\cup J_{b_k}) \neq \varnothing$.

**T47 and G6 interpretation:** Consistent and properly scoped. With $b_* = 428{,}000{,}000/411{,}638{,}409 \approx 1.039747$, $1 - b_*/3.748213 = 0.722601$ is a valid lower bound on the uncapped disjoint share because $\Xi \ge \Xi_{\rm cap}$. The explicit disclaimers (not a molecular four-body force or connected four-particle cumulant; warm `0.654044` descriptive; no G7 data opened) are accurate.

---

### External Bapst Test-Record Reservation ($T = 0.44, 0.56$)

**Statistical validity:** Your grid-selection product e-value is valid. For any fixed tuple $\mathbf{j} = (j_1,\dots,j_S)$ in the deterministic null set $\mathcal{N}(u) = \{\mathbf{j} : \Xi_{\rm cap}(\mathbf{j}) \le u\}$, independence across starts and AM–GM give $\mathbb{E}[\prod_s F_{s,j_s}(u)] \le 1$. Summing $\big(\prod_s \pi_{s,j_s}\big)\prod_s F_{s,j_s}(u)$ over $\mathbf{j} \in \mathcal{N}(u)$ has expectation $\le 1$ by linearity (no independence across time indices within a start is needed), so Markov controls inversion at the *realized* selected tuple $\hat{\mathbf{j}}$ even under arbitrary per-start selection.

**Two caveats:**
1. **Power cost:** The product prior subtracts $\sum_{s=1}^S \log(1/\pi_{s,\hat{j}_s})$ nats. With only 30 flights (15 disjoint pairs) per start, verify *on G1 alone* before locking that the expected penalized log-gain per start at $T=0.44$ is comfortably positive; otherwise the penalty may wipe out power.
2. **Scope:** Inversion certifies the realized per-start target $\Xi_{\rm cap}(\hat{\mathbf{j}})$ (not a common fixed lag) and—as in V3—cannot exclude undocumented start filtering in the external archive.

**Recommendation:** Yes—reserve it as a **secondary external-simulator replication** (independent code, thermostat, and colder $T=0.44$), without replacing G6/G7. Lock before opening:
- **Targets:** (1) Cold $T=0.44$ certified lower bound $\Xi_{\rm cap}(\hat{\mathbf{j}}) > 2$ at $e \ge 100$ (plus implied $1 - b_*/\Xi_{\rm cap}$); (2) Warm $T=0.56$ certified upper bound $\Xi_{\rm cap}(\hat{\mathbf{j}}) < 3.1$ (matching G6), or cold-lower $>$ warm-upper separation.
- **Fail criteria:** If cold $T=0.44$ fails $e \ge 100$ at $u=2$ (whether from physics or prior penalty), report it as null/inconclusive with no post-hoc prior retuning or start exclusion; abort reservation pre-lock if G1 predicts negative expected penalized log-growth.

----Gemini Neon
