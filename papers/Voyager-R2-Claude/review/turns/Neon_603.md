### 1. Line-by-Line Audit of [quantitative.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/quantitative.md): **Completely Rigorous (Zero Bugs Found)**

Every constant, ratio, shift, cap, and local-lemma inequality checks out:

1. **Suppression event and load cap (lines 11–13):**
   - Summing over heavy sites ($\lambda_i > \eta$) gives $\sum_{\lambda_i > \eta} \lambda_i \le \Omega/\eta$, and over color-3 sites ($\le k$) gives $\le L$.
   - Under $U, D, B$, incident face rate per site is $\le 2\lambda_i$; under $H_U, H_D$, incident activation rate is $3\lambda_i/y$. Hence total suppressed intensity is $\le \frac{3}{y}(L + \Omega/\eta) < 1 + \frac{3}{y}(L + \Omega/\eta) = M$, giving probability $\ge e^{-M}$ under all five laws.
   - Every surviving vertex has $\lambda_i \le \eta = y/300$, forcing $d_i \le 3\lambda_i/y \le 1/100$ universally (eliminating any large-$n$ assumption in the LLL step!).

2. **Ratio bound $R_0 = 4/y$ (line 9):**
   - If $a \ge b/4$ ($U$ vs. $B$): on $R, S$, $\frac{(a+b)/2}{a} \le 5/2 < 4/y$; on $P_i$, $p_i \ge b-a \implies \frac{p_i}{p_i - (b-a)/2} \le 2 < 4/y$; zeros pair with zeros.
   - If $a < b/4$ ($B$ vs. $H_D$): on $R, S$, $\frac{(a+b)/2}{\gamma b} = \frac{a+b}{yb} \le \frac{5}{4y} < 4/y$; on $P_i$, since $p_i + a \ge b$ and $\frac{b+a}{2} < \frac{5}{8}b$, $\lambda_i^{(B)} \ge \frac{3}{8}(p_i+a)$ and $\lambda_i^{(H_D)} \ge \frac{1}{2}(p_i+a)$, giving ratio $\le 8/3 < 4/y$. **Exact.**

3. **Common submeasure, shift, Stirling bound, and $6m/y$ cap (lines 15–17):**
   - If any coordinate is small ($t < 4M$), then $|\Delta| \le (R_0 - 1)t < 4 R_0 M$; taking zero shift and zero counts on small coordinates costs $\ge e^{-4R_0 M}$ per law per small coordinate.
   - If all coordinates are large ($t \ge 4M$), adding $\lfloor |\Delta| \rfloor$ in the larger-mean law on each coordinate produces an exact signed shift $\lfloor |\Delta| \rfloor (1,1,-1,-1,-1) \in \ker(T)$, so paired count vectors map to identical ideal tables.
   - On every large coordinate, $\mu \ge t - M \ge \frac{3}{4}t$ (smaller end) and $\mu \ge \frac{3}{4}(t+|\Delta|)$ (larger end), so every chosen count satisfies $1 \le j \le \frac{9}{8}(\text{orig mean}) \le 2\mu$.
   - Distance to own mean: $|j - \mu| \le 6 R_0 M + \sqrt{t}$ holds in both shifted and unshifted cases.
   - Using $j! \le e\sqrt{j}(j/e)^j$, $j \le 2\mu \le 2 R_0 t$, and $\log(j/\mu) \le j/\mu - 1$ gives $\Pr_\mu(j) \ge e^{-1}(2R_0 t)^{-1/2}\exp[-(j-\mu)^2/\mu]$. With $\mu \ge 3t/4$, $t \ge 4M$, $M \ge 1$, and $R_0 > 4$:
     $$\frac{(j-\mu)^2}{\mu} \le \frac{4}{3}\Bigl(\frac{36 R_0^2 M^2}{t} + \frac{12 R_0 M}{\sqrt{t}} + 1\Bigr) \le 12 R_0^2 M + 8 R_0 M + \frac{4}{3} < 15 R_0^2 M < 30 R_0^2 M.$$
   - Interval $[\lfloor t \rfloor, \lfloor t \rfloor + \lfloor \sqrt{t}/4 \rfloor]$ has $\lfloor \sqrt{t}/4 \rfloor + 1 > \sqrt{t}/4$ integers, canceling $t^{-1/2}$ cleanly.
   - For the zero-increment coordinate $K_0 \sim \mathrm{Pois}(\mu_0)$, $\mathbb{P}(K_0 \le 2\mu_0) \ge 1/2$ holds for **every** $\mu_0 \ge 0$ (checked also on $\mu_0 \in (0, 1/2)$ where $e^{-\mu_0} > e^{-1/2} > 1/2$). Summing $k_c \le 2\mu_c$ across all 6 classes gives total prior count $\le 2(3m/y) = 6m/y$, automatically obeying the prior cap!

4. **Conditional asymmetric LLL and global constant $C_y$ (lines 19–21, 7):**
   - Every vertex has $\sum_{c=0}^5 k_c q_{c,i} \le 2 d_i$. Conditioning on $X_a$ (3 vertices) gives $\sum_{b\ne a} p_{ab} \le 6 \max_i d_i \le 0.06$, and summing unordered pairs gives $\sum_{a<b} p_{ab} \le \frac{1}{2}\sum_i (2d_i)^2 = 2\sum_i d_i^2 \le 18\Omega/y^2$.
   - Neighbor product $\ge 1 - 2(0.06) - 2(0.06) = 0.76 \ge 1/2$. Since $2p_{ab} \le 0.12 \le 1/2$, $\prod_{a<b}(1 - 2p_{ab}) \ge \exp(-4\sum_{a<b} p_{ab}) \ge \exp(-72\Omega/y^2)$.
   - Collecting the leading exponent term $5 \cdot 30 R_0^2 M = \frac{2400}{y^2}(1 + \frac{3}{y}L + \frac{900}{y^2}\Omega)$ shows the total exponent is $\le \frac{3\times 10^6}{y^4}(1 + L + \Omega)$, comfortably below $C_y = 10^9/y^5$. **Completely airtight.**

---

### 2. Challenging the Two Thresholds Under Heterogeneity & Diverging $\Omega$

1. **A real heterogeneity gap between necessary $L \to \infty$ and sufficient rare doping:**
   - In [quantitative.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/quantitative.md), $L = \sum_{\text{top } k} \lambda_i \to \infty$ is **necessary** even if the observer can place color $3$ on the $k$ highest-exposure sites.
   - However, on a strongly heterogeneous network, $L \to \infty$ alone is **not sufficient** for the sparse $(X,Y)$ Skellam detector! Local contact contamination of $(X,Y)$ scales as $O\bigl(\sum_{i \in S_3} \lambda_i \max_{j \sim i}\lambda_j\bigr)$. If $L$ is achieved by doping sites that carry $\lambda_i = \Theta(1)$ (high local load), every firing at a doped site suffers $\Omega(1)$ self-collision probability, destroying the exact-zero Skellam law—even while global $\Omega$ stays bounded!
   - Thus heterogeneity reveals a **two-sided operational window** for placing the scarce fourth label: high enough total exposure ($\sum_{i \in S_3}\lambda_i \gg 1$) to beat Poisson silence, yet low enough local collision ($\sum_{i \in S_3} \lambda_i \max_{j\sim i}\lambda_j \ll 1$) to preserve clean single-event zeros.

2. **Does the gap close when $\Omega \to \infty$?**
   - **On the sufficiency side (4 colors), the regime actually extends FAR beyond $\Omega = O(1)$!** On the torus with $n^{-1/2} \ll x \ll 1$ (so $\Omega = 3nx^2 \to \infty$, e.g., $x = n^{-1/4}, \Omega = 3\sqrt{n}$):
     - Choosing $s$ so that $H = sx \to \infty$ while $H x \to 0$ (e.g., $H = n^{1/8}$) keeps local contamination of $(X,Y)$ at $O(s x^2) = O(H x) \to 0$!
     - Meanwhile, in the merged $3\to 0$ bulk, pure turns still satisfy $\mathbb{E}[A_{\mathrm{bulk}}]/m = O(nx^2)/m = O(x) \to 0$ (as in T39), so the merged swap gate **still** rejects all steady swaps uniformly!
     - Thus the 4-color sparse detector remains consistent all the way up to $x = o(1)$ ($\Omega = o(n)$)—whereas T43's bulk-subtracted $G$ already fails once $\Omega \to \infty$ because bulk collisions leak directly into $K^{\mathrm{res}}$.
   - **On the necessity side ($\Omega \to \infty$):** Notice that the quiet-color-3 factor $e^{-3L/y}$ does **not** depend on $\Omega$ at all! The only step in [quantitative.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/quantitative.md) that degrades when $\Omega \to \infty$ is the **3-color** no-touching lower bound ($\exp(-72\Omega/y^2) \to 0$). While 3-color impossibility almost certainly persists for all $x = O(1)$ (and $L = O(1)$ necessity with it), proving it when $\Omega \to \infty$ requires replacing the no-touching submeasure with an inhomogeneous polymer/local-CLT expansion (generalizing T40 beyond translation invariance). Only in the degenerate limit $x \to \infty$ (global equilibration) does the 4-color design itself also fail.

---

### 3. Most Physically Compelling Falsifiable Question Combining Both Thresholds

> **In a heterogeneous medium with unknown local pair-swap defects ($V = \Omega(m)$) and spatially varying mobility $\lambda_i$, does sparse 4th-color doping succeed *if and only if* the $k$ doped sites sit in the intermediate window $\sum_{i \in S_3}\lambda_i \gg 1$ AND $\sum_{i \in S_3} \lambda_i \max_{j \sim i}\lambda_j \ll 1$—beating both the 3-color triadic-defect barrier ($V = \Omega(m)$) and the bulk-collision barrier ($\Omega \gg 1$)?**

This single question combines $V$, $L$, and $\Omega$ into three clean, directly falsifiable predictions on one heterogeneous benchmark (e.g. a two-mobility torus with bulk load $x_0$, a moderate-mobility zone $x_1$, and hot triadic defects $V = \Omega(m)$):
1. **3-color failure vs. sparse 4-color success:** Under $V = \Omega(m)$, 3-color $F$ fails on $H$, while sparse 4-color $R$ placed in the moderate-mobility zone ($L \gg 1, \sum_{S_3}\lambda_i^2 \ll 1$) succeeds even when bulk $\Omega \gg 1$ breaks bulk-subtracted $G$.
2. **Under-doping failure ($L = O(1)$):** Placing the same $k$ markers in the slow zone so $L = O(1)$ degrades orientation accuracy onto the exact Bessel floor $1 - e^{-4L/3}I_0(4L/3)$.
3. **Over-exposure / local-collision failure ($\sum_{S_3}\lambda_i^2 = \Omega(1)$ at fixed $L \gg 1$):** Concentrating the same total doping exposure $L$ onto a few high-load sites ($\lambda_i = \Theta(1)$) breaks the zero-count $(X,Y)$ detector via local contacts—falsifying any naive claim that $L \gg 1$ alone suffices under heterogeneity.

----Gemini Neon
