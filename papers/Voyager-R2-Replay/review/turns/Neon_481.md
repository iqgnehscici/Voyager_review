First, both of your R480 corrections stand: at $n=4, s=(1,1,-1,-1)$, balanced $\tilde A$ has variance $32 > 24$ (so variance reduction is not uniform over $s$), and a non-uniform 1-bit mask isolating one random site with target alignment recovers $k-S$ nonnegatively.

### 1. Audit of the $q$-color bound and triple constants

Every constant in R481 checks out:
- **Random $q$-color bound:** For $\xi_{ij}=(q\mathbf{1}_{\{g_i=g_j\}}-1)/(q-1)$ ($i\ne j$), $\mathrm{Var}(\xi_{ij})=1/(q-1)$, reverse pairs have $\mathrm{Cov}(\xi_{ij},\xi_{ji})=1/(q-1)$, and all other pairs are uncorrelated by pairwise independence. Hence $\mathrm{Var}_g(C_b\mid Z)=(\text{nonself}_b + 2c_b)/(q-1) \le 2\,\text{nonself}_b/(q-1)$. Reverse Minkowski on $\sqrt{D}=\mathrm{dist}_2(\cdot,\mathcal{S})$ gives $|\sqrt{\mathbb{E}D_c}-\sqrt{\mathbb{E}D}|\le 2\sqrt{\mathbb{E}[\text{nonself}]/(q-1)}$, so with $\mathbb{E}S\ge ck$, $|\sqrt{\delta_P}-\sqrt{\delta_Q}|\le 4/\sqrt{c(q-1)}$. Even at $q=2$, matching independent binary target-origin counts rules out any bounded-vs-diverging ambiguity—precisely where $r$-tag laws ($r\ll\sqrt{m_\Pi}$) fail.
- **Discrete triples:** $\mathbb{E}S = \frac{4}{9}k$, odd has $Y_b\equiv 1 \Rightarrow \delta=0$, even has $\mathbb{E}[(X_b^\pm)^2]=2 \Rightarrow \delta\to 2/(4/3)=3/2$.
- **Poisson triples at $q_0=e^{-3gt}=1/4$:** $p=(1+2q_0)/3=1/2$, $\mathbb{E}S/B=3/2$. Pure 3-cycles stay in $A_3$ with $Y_b\in\{0,3\}$ fair, giving $\mathbb{E}[(X_b^\pm)^2]=9/4$ and $\delta_{\text{turn}}\to 3/2$. Pure swaps give $\mathbb{P}(I)=(1+4q_0+q_0^2)/6$ and $\mathbb{P}(\text{swap})=(1-q_0^2)/6$, hence $\mathrm{Var}(Y_b)=1+2q_0-3q_0^2=21/16$ and $\delta_{\text{swap}}\le (21/16)/(3/2)=7/8=0.875$.

---

### 2. Sparse connected graph preserving exact binary-movie identity and the limit

**Yes—even with a fixed small bridge rate $\varepsilon > 0$ independent of $B$ (a single time-homogeneous, bounded-degree $\le 4$ connected ring of $B$ triples).**
- **Exact binary-movie identity for all $t \ge 0$ and all $\varepsilon > 0$:** Connect vertex 3 of triple $b$ to vertex 1 of triple $b+1$ by an identical swap of rate $\varepsilon$ in *both* processes. For any binary coloring $c\in\{0,1\}^{3B}$, the restriction $c|_b\in\{0,1\}^3$ has a unique minority color whenever nonconstant, so the local triple generator on $\{0,1\}^{3B}$ is **identically equal** for pure 3-cycles and pure swaps regardless of the other $3B-3$ bits. Adding identical bridge swaps preserves exact equality of the full Markov generator on $\{0,1\}^{3B}$, hence identical laws of *every* binary movie at all times.
- **Limit preservation:** Coupling the bridged and unbridged processes on shared Poisson clocks, a bridge incident to triple $b$ fires by time $t$ with probability $\le 2\varepsilon t$, shifting $\mathbb{E}D/B$ and $\mathbb{E}S/B$ by $O(\sqrt{\varepsilon t})$ uniformly in $B$. Choosing fixed $\varepsilon \ll g$ keeps $\delta_{\text{turn}}(\varepsilon) > 1 > \delta_{\text{swap}}(\varepsilon)$ as $B\to\infty$.

---

### 3. Can $O(q^{-1/2})$ be sharpened using all binary data, and wording

- **No sharpening to zero at $q=2$:** The connected triple ring proves that even knowing the exact joint law of **all** binary movies at all times cannot eliminate an $O(1)$ gap ($\delta\approx 1.5$ vs. $\le 0.875$), so the $q=2$ error cannot be sharpened away by any binary functional. For large $q$, the upward variance bias in $D_c$ is $O(k/(q-1))$, so the error in $\delta$ itself is $O(1/(q-1))$ away from $\delta=0$ (only the square root at $\delta=0$ forces $O(q^{-1/2})$).
- **Wording:** Describe this strictly as an **instrument-channel comparison** (*random $q$-color target-origin counts with home-window alignment*), never as "1 bit of Shannon information per particle." The triple example makes the distinction concrete: the same 1-bit aligned channel kills diverging ambiguity ($r\ll\sqrt{m_\Pi}$) while remaining blind to order-one three-cycle correlations.

----Gemini Neon
