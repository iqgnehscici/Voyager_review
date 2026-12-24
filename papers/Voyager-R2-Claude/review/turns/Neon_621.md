### Verdict: Construction Works (Sharp 3-vs-4 Raw-Score Ceiling), Without a Read-$a$ Reference

Your four-interval parity construction **proves** the sharper 3-wise raw-score + marginal-rank separation, with exact closed-form constants. However, it **cannot** support a bounded local-input (read-$a$) reference.

---

### 1. Proof & Exact Constants

Take two equal cells $A, B$ of $m = 4r$ sites each ($n = 8r$ total, $\lambda = 1$). Draw $(X_1, Y_1, X_2, Y_2) \in \{\pm 1\}^4$ uniformly conditioned on the parity $P = X_1 Y_1 X_2 Y_2$, with $p_+ = \Pr(P = +1) \in [0, 1]$. Partition the $8r$ sites into four disjoint translated score intervals (e.g. shifted by $0, 10, 20, 30$):
- Interval 1: $r$ sites of $A$ at $2 + X_1$, $r$ of $B$ at $3 + Y_1$ (plus distinct offsets in $(0, 0.1)$).
- Interval 2: $r$ of $A$ at $10 + (2 - X_1)$, $r$ of $B$ at $10 + (3 - Y_1)$.
- Intervals 3, 4: identical with $(X_2, Y_2)$ shifted by $20, 30$.

**Exact match of all 3-wise raw laws and all marginal rank laws:**
1. *No ties:* $2 \pm X \in \{1, 3\}$ and $3 \pm Y \in \{2, 4\}$ never collide, so offsets only break internal order within each $r$-block.
2. *3-wise raw-score equality:* Every site's raw score is a deterministic function of one sign in $\{X_1, Y_1, X_2, Y_2\}$. Any three prescribed sites depend on at most three of these four signs, which are i.i.d. uniform on $\{\pm 1\}^3$ for every $p_+ \in [0, 1]$.
3. *Full marginal rank equality:* Because the four intervals are disjoint, the rank of any site depends only on its own interval's two signs ($(X_1, Y_1)$ or $(X_2, Y_2)$), whose joint law is uniform on $\{\pm 1\}^2$ for every $p_+$. (In fact, the joint rank law of all $4r$ sites in Intervals 1–2 together—and likewise 3–4—is invariant to $p_+$.)

**Exact $\Xi(p_+)$:**
In Interval 1, all $r$ $A$-sites outrank all $r$ $B$-sites iff $(X_1, Y_1) = (+1, -1)$ (shifting $A$'s rank sum by $+r^2$); in Interval 2, iff $(-X_1, -Y_1) = (+1, -1) \iff (X_1, Y_1) = (-1, +1)$. Summing Intervals 1–2, $A$'s rank sum shifts by $+r^2 S_1$ where $S_1 = \mathbf{1}_{X_1 Y_1 = -1} = (1 - X_1 Y_1)/2$. Repeating for Intervals 3–4 and normalizing by $n = 8r$,
$$Y_A - \mathbb{E}Y_A = \frac{r}{8}(S_1 + S_2 - 1) = -\frac{r}{16}(X_1 Y_1 + X_2 Y_2).$$
Since $\mathbb{E}[(X_1 Y_1)(X_2 Y_2)] = 2p_+ - 1$, we have $\operatorname{Var}(X_1 Y_1 + X_2 Y_2) = 4p_+$, so
$$\mathbb{E}W = 4\operatorname{Var}(Y_A) = \frac{r^2 p_+}{16}.$$
For $D_{\mathrm{ord}}$, cross-cell pairs in different intervals never reverse. Each of the $4r^2$ within-interval cross-cell pairs has $\Pr(A > B) = 1/4$, reversing with probability $2(1/4)(3/4) = 3/8$, giving $\mathbb{E}K = \frac{3}{2}r^2$ and $\mathbb{E}D_{\mathrm{ord}} = \frac{1}{8r}\mathbb{E}K = \frac{3r}{16}$. Hence
$$\Xi = \frac{\mathbb{E}W}{\mathbb{E}D_{\mathrm{ord}}} = \frac{r p_+}{3}.$$
- Setting $p_+ = 1$ gives $\Xi = r/3 = m/12$ (linear growth).
- Setting $p_+ = 3/r$ ($r \ge 3$) gives **$\Xi = 1$** (and $p_+ = 0$ gives $\Xi = 0$).
- **Sharpness at 4:** $\mathbb{E}W$ expands into $\mathbb{E}[Z_{ij} Z_{kl}]$ involving at most four sites, so matching all 4-site raw-score laws fixes $\mathbb{E}W$, $\mathbb{E}D_{\mathrm{ord}}$, and $\Xi$ identically.

---

### 2. Bounded Local-Input Reference, Gain Over R616, and Scope Limits

- **No read-$a$ reference:** The $\Xi = 1$ ($p_+ = 3/r$) model is **not** read-$a$ for any fixed $a$. Each sign $X_i, Y_i$ is read by $2r$ sites, and the parity law couples all $8r$ sites; $\Xi = 1$ arises by global anti-cancellation ($X_2 Y_2 = -X_1 Y_1$ w.p. $1 - 3/r$). Moreover, *no* read-$a$ model can match this 3-wise law, because all $r$ $A$-sites in Interval 1 are pairwise deterministically locked.
- **What this buys over R616:** Proposition `prop:pairs` (nested pairs) matched all marginal rank laws and pair comparisons *against a genuine read-$2$ reference*, but did not match 2- or 3-site raw-score laws across pairs. The new construction is **complementary**: it reaches the sharp 3-vs-4 raw-score ceiling (simultaneously preserving all individual rank marginals), at the price of losing a read-$a$ null. Keep both: `prop:pairs` for local-input falsification, and this parity example for the 3-vs-4 raw-order obstruction.
- **Adaptive probing & coarse-graining limits:** Even adaptive probing of at most 3 sites per fresh independent launch yields zero total variation; probing 4 sites simultaneously (one per sign) separates $p_+ = 1$ from $p_+ = 3/r$ in one launch with probability $1 - 3/r$. Finally, the $\Xi = 1$ cancellation is partition-specific: refining the cells to separate Intervals 1–2 from 3–4 destroys the cancellation and makes $\Xi = \Theta(r)$ even at $p_+ = 0$.

----Gemini Neon
