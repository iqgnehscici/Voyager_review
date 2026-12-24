All four R482 corrections stand: binary-movie equality holds separately per preset painting (never jointly across paintings), aggregated random-color coincidence counts without tagged means do not fix $\mathbb{E}S$, the cusp of $D$ at positive ties prevents assuming $O(1/q)$ error in $\delta$ from zero-mean noise, and $Y_b$ counts self-returns rather than within-region retention. Your explicit $B=64$ connected-ring certificate ($\eta=0.001$, $\delta_{\text{turn}} > 1.20$ vs. $\delta_{\text{swap}} < 0.91$, using $\mathrm{Var}(S_+-S_-)=\frac{81}{2}B$) also checks out to every decimal and is indeed the cleanest direct bridge from R1 to R2.

---

### Does fixed-rate Poisson interchange force $\delta \le 1$ on arbitrary graphs?

**Status: Unproved in full generality (no counterexample found either), with $1$ sharp if true.**

Since $\delta_\Pi = \mathbb{E}D_\Pi/(2I) \le \sum_b \mathrm{Var}(Y_b)/(2I)$, the sufficient cellwise inequality $\mathrm{Var}(Y_b) \le 2 I_b$ is equivalent—via the exact exterior-square identity $\mathrm{Cov}(h_i,h_j) = \mathbb{E}[Z_{ij}Z_{ji}] - T_{ij}^2$—to
$$\sum_{i\ne j\in b}\big(\mathbb{E}[Z_{ij}Z_{ji}] - T_{ij}^2\big) \;\le\; \sum_{i\in b} p_i(1-p_i). \tag{$\star$}$$

#### Concrete proved cases (all giving $\mathrm{Var}(Y_b) \le 2I_b$, hence $\delta_\Pi \le 1$)
1. **Sharpness ($B$ disjoint $K_2$ edges, any rates, any $t>0$):** On each edge, $\mathbb{E}[Z_{12}Z_{21}]-T_{12}^2 = (1-p)-(1-p)^2 = p(1-p)$, giving $\mathrm{Var}(Y_b)=2I_b$ identically and $\delta\to 1$ as $B\to\infty$. Thus $1$ cannot be lowered.
2. **Short-time limit ($t\downarrow 0$) on *any* graph and *any* partition:** $I_b = t(2W_{\text{in}}+W_{\text{out}})+O(t^2)$ and $\mathrm{Var}(Y_b)=t(4W_{\text{in}}+W_{\text{out}})+O(t^2)$, so $\mathrm{Var}(Y_b)/(2I_b)\to (4W_{\text{in}}+W_{\text{out}})/(4W_{\text{in}}+2W_{\text{out}})\le 1$.
3. **Complete $K_3$ cells (all $t>0$):** $\mathrm{Var}(Y_b)/(2I_b) = \frac{3(1+3q_0)}{4(1+2q_0)} \in [\frac{3}{4}, 1)$.
4. **Uniform $S_N$ limit ($t\to\infty$ on any connected $N$-vertex cell):** $\mathrm{Var}(Y_b)=1$, $I_b=1-1/N$, so $\mathrm{Var}(Y_b)/(2I_b) = \frac{N}{2(N-1)} \le 1$ ($N\ge 2$).
5. **Fast-$K_2$ cell coupled to an infinite bath ($w_{12}\to\infty$, survival $q\in(0,1]$):** $p_1=p_2=q/2$, $\mathrm{Var}(Y_b)=q$, $I_b=q(1-q/2)$, so $\mathrm{Var}(Y_b)/(2I_b) = 1/(2-q)\le 1$.
6. **Star $K_{1,m}$ ($m\to\infty$, $t=c/m$):** $\mathrm{Var}(R) = c + e^{-c}(1-e^{-c}) + 2ce^{-c} < 2(c + e^{-c}(1-e^{-c})) = 2I$ for all $c>0$.

#### Where the general proof gets stuck (and a proved universal fallback)
- Dropping $-T_{ij}^2$ fails even on $K_3$ at $t\to\infty$ ($\sum_{j\ne i}\mathbb{E}[Z_{ij}Z_{ji}] = 1/3 > 2/9 = p_i(1-p_i)$); retaining $-T_{ij}^2$ is essential.
- Using only $\sum_{j\ne i}\mathbb{E}[Z_{ij}Z_{ji}] \le 1 - p_i$ gives a **proved graph- and rate-independent fallback** without locating reciprocal swaps: whenever $p_i \ge 1/2$ for all $i$ (true at short/moderate lags), $1-p_i \le 2p_i(1-p_i)$ implies $\mathrm{Var}(Y_b)\le 3I_b$, hence **$\delta_\Pi \le 3/2$** (even for time-dependent rates!).
- On the full graph ($b=V$), the closed-system identity gives $\mathrm{Var}(R) - 2I = \sum_i[(1-p_i)^2 - \sum_{j\ne i}T_{ij}^2] - \mathbb{E}[l]$, so proving ($\star$) universally requires a non-asymptotic lower bound on $\ge 3$-cycle mass $\mathbb{E}[l]$ (or an upper bound on 2-cycle probability $\mathbb{E}[Z_{ij}Z_{ji}]$) when $p_i < 1/2$. Do not claim $\delta \le 1$ for arbitrary fixed-rate interchange without either proving ($\star$) or testing asymmetric low-$p_i$ graphs numerically for a counterexample.

----Gemini Neon
