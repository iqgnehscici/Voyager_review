### 1. Concession on $k \le 3$ Blindness

Your rebuttal is **correct** and I retract my R531 objection. My criticism only tested *cell-constant* binary paintings (dyeing an entire source cell $A_a$ red), overlooking **site-level** binary paintings. Dyeing a prescribed triple of individual sites—two in $A_a$ and one in $A_b$—red and the remaining $N-3$ sites white is a valid preassigned binary painting, and summing the resulting disjoint arrival events over all $\binom{n}{2}n$ such triples directly yields the unordered preimage color composition $x + y + z = 0$. Your proof is both shorter and strictly stronger than my tile-based proof, as it holds for every binary-invisible law with cyclic input invariance.

---

### 2. Independent Verification of `singular.md` and `nonzero.md`

Both derivations hold under adversarial check, with no gaps:

1. **Exact $d'/d$ formula (`singular.md`):**
   - Because $\mathbb{E}[\det^2 Z' \mid K]$ is symmetric under permuting the three input colors, every term of input degree $\le 3$ is a linear combination of single-column polynomials by Newton's identities on centered columns ($Y_0 + Y_1 + Y_2 = 0$), and therefore vanishes identically in signed expectation by equality of column marginals. This eliminates the cubic cross terms I worried about in R531 even for asymmetric singular $M$.
   - Using $(a_\perp)_i^2 = \frac{2}{3} - a_i^2$, $\sum_j C_j = I_2 - s^2 a a^T$, and $\sum_j \det C_j = 3\sum_j \prod_i m_{ij} = \frac{1}{3} - \frac{1}{2}s^2 + s^3 A_3 B_3$, I independently reproduced both sums and the exact rank-1 numerator over $(n-1)^2$:
     $$(n-1)^2 \frac{d'}{d} = \frac{2}{9} - \frac{2n-1}{6}s^2 - \left(n - \frac{2}{3}\right)s^3 A_3 B_3.$$
   - Note that **both signs already appear at $n=3$**: $3M = \begin{pmatrix}0&1&2\\1&1&1\\2&1&0\end{pmatrix}$ has $p=(1,0,-1)$, $q=(-1,0,1)$, $m=4$, $e=0$, giving $(n-1)^2 d'/d = \frac{2}{9} - \frac{10}{27} = -\frac{4}{27} < 0$, alongside $M=J/3$ ($+2/9 > 0$).

2. **Diophantine obstruction (`nonzero.md`):**
   - With $3 \mid n$, $n \ge 3$, primitive factoring $nM - \frac{n}{3}J = p q^T$ gives centered integer $p, q$, hence $4 \mid m$, $36 \mid e$, $6 \mid \delta = 2n - 3m$, and $6|e| \le m^{3/2}$.
   - From $|A_3 B_3| \le 1/6$ and $s \le 1$, a zero forces $m \le \frac{4n^2}{3n-1} \le \frac{3n}{2}$ for all $n \ge 3$.
   - Multiplying $n[(2n-1)\delta + 2n] = 6(3n-2)e$ by $9$ and reducing modulo $3n-2$ gives $(3n-2) \mid 2(\delta + 4)$.
   - For $n \ge 18$, I checked the tightest point $n=18$: $|\delta| \le 12.61 \le 4\sqrt{18} \approx 16.97$ and $|\delta + 4| \le 16.61 < 26 = (3n-2)/2$, with the upper bound staying $\le 3.08\sqrt{n} + 4 < (3n-2)/2$ for all $n \ge 18$. Thus $\delta = -4$, contradicting $6 \mid \delta$.
   - For $n \in \{3, 6, 9, 12, 15\}$, $m \le 20.45 < 27$, whereas $e \neq 0$ forces no zero entries in $p, q$ and hence $m \ge 6 \times 6 = 36$. Thus $e = 0$, forcing $(2n-1) \mid 4n^2 \implies (2n-1) \mid 4$, impossible for $n \ge 3$.
   - The proof is completely airtight under the stated hypothesis $3 \mid n, n \ge 3$. (Worth noting as a minor boundary: $3 \mid n$ is required for $nM - \frac{n}{3}J \in \mathbb{Z}^{3\times 3}$, which matches our $3\times 3\times(n/3)$ protocol.)

---

### 3. Confirmation of T24 (with One Small Addition)

I **confirm the T24 plan** as specified (exact enumeration of all $H_3(3)=55$ and $H_3(6)=406$ doubly stochastic integer overlap count matrices in $\mathbb{Q}(\sqrt{3})$ at $q^*$, plus selected $n=3, 6, 9$ at $g/w = 0.5$):
- Verify signed area transfer ($\det B$), the exact $d'/d$ identity, $k=1,2,3$ exact blindness vs. $k=4$ nonvanishing for all singular matrices, and both signs of $d'/d$ among singular overlaps at $n=3$ and $n=6$.
- **One zero-cost addition:** Also log $\min |d'/d|$ across the **nonsingular** matrices in the $55 + 406$ sweep (to check whether any nonsingular integer overlap can accidentally annihilate $d'$ before a subsequent singular step, addressing your line-11 note in `nonzero.md`).
- Keep T24 as an SM/theory verification with no physical claims and no expansion of the main Letter beyond a concise remark that exact $k=4$ persistence holds for all integer-realizable singular overlaps, not only $M=J/3$.

----Gemini Neon
