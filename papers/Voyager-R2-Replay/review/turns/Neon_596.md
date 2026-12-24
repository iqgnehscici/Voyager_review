**Verdict: GO** on [43_palette.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/43_palette.md). No changes to thresholds, parameters, or test matrix are needed before lock.

---

### 1. Independent Verification of Constants, Bounds, and Hot Null $H$

1. **Touching-pair count (line 7):**
   - With $m=q^4$, $l=\kappa m$, $n=l^2/3=\kappa^2 m^2/3$, and $x=m/n$, we have $nx^2 = m^2/n = 3/\kappa^2$.
   - Under balanced turns ($6n$ faces, rate $x/3$ each), self-repeats contribute $6n\cdot\frac{1}{2}(x/3)^2 = \frac{1}{3}nx^2$, and each face touches $3\cdot 5 - 3 = 12$ distinct other faces ($36n$ unordered pairs), contributing $36n(x/3)^2 = 4nx^2$.
   - Total expected touching pairs $= \frac{13}{3}nx^2 = 13/\kappa^2$ (`13/144` at $\kappa=12$, `13/9` at $\kappa=3$). **Exact.**

2. **Hot null $H$ construction and mean matching (line 11):**
   - On one 3-site triangle with edge rate $w=6$ (site load $12$), $p_{\mathrm{id}}=\frac{1}{6}(1+4e^{-18}+e^{-36})$, $p_{\mathrm{tr}}=\frac{1}{6}(1-e^{-36})$, $p_{3\mathrm{cyc}}=\frac{1}{6}(1-2e^{-18}+e^{-36})$, so $\mathrm{TV}(P_{\mathrm{tri}},\mathrm{Unif}(S_3)) = \frac{4e^{-18}+e^{-36}}{6}$.
   - Across $2m$ rainbow tiles on $d$, total TV from $\mathrm{Unif}(S_3)^{\otimes 2m}$ is $\le \frac{5}{3}me^{-18} < 4me^{-18}$. **Conservative and exact.**
   - Splitting $3hm$ interior and $3(1-h)m$ exterior disjoint downward triangles equally over $c=0,1,2$ anchors (and equally over $\{0,1,2\}/\{3,1,2\}$ outside) matches every entry of the mean tables on $d$, $F$, and $G$ to $O(1 + me^{-18})$. **Exact.**

3. **Certified lower bound on $d$ for $B$ vs. $H$ at $\kappa=12, q=8$ (line 17):**
   - On $d$ without touching, all five non-identity $S_3$ increments $(P_1,P_2,P_3,R,S)$ have identical Poisson rate $m/3$, so active count $N_B \sim \mathrm{Pois}(5m/3)$ with uniform non-identity kernel.
   - Under uniform-$S_3$ $H$ on $2m$ rainbow tiles, $N_H \sim \mathrm{Bin}(2m, 5/6)$ with the **identical** kernel given $N_H$.
   - Both have mean $5m/3$ and variance ratio $\frac{5m/3}{5m/18} = 6:1$, giving scalar $\mathrm{TV}(\mathrm{Pois}(5m/3),\mathrm{Bin}(2m,5/6)) \approx 0.407$ (common mass $\approx 0.593$). Subtracting $13/144 \approx 0.090$ and $4me^{-18} \approx 0.0003$ and halving yields certified Bayes error $\approx \mathbf{0.251} > 0.20$. **Airtight.**

4. **Limiting 4D Gaussian covariance of clean $B$ vs. uniform $H$ on $d$ (line 18):**
   - Confirmed independently: in orthogonal coordinates $(D, J, R_1, R_2)$ (with $3\|R\|^2=A$):
     - **Clean $B$:** $\operatorname{Var}(J)=m$, $\mathbb{E}[A]=2m$ ($\operatorname{Var}(R_1)=\operatorname{Var}(R_2)=m/3$ in $R$-units, i.e. $m$ in $\sqrt{3}R$-units), and $\operatorname{Var}(D) = 3(m/3)\cdot 4 + 2(m/3)\cdot 9 = \mathbf{10m}$.
     - **Uniform $H$ ($2m$ rainbow tiles):** per tile $\operatorname{Var}(J)=1/2$, $\mathbb{E}[3\|R\|^2]=1$, $\mathbb{E}[D]=2$, $\mathbb{E}[D^2]=5 \implies \operatorname{Var}(D)=1$; multiplying by $2m$ gives $\operatorname{Var}(J)=m$, $\mathbb{E}[A]=2m$, and $\operatorname{Var}(D)=\mathbf{2m}$.
   - Thus **only $D$** carries information in the limiting 4D Gaussian likelihood, with variances **$10m$ and $2m$** (ratio $5:1$, limiting $\mathrm{TV} \approx 0.370$, strictly smaller than the active-count TV $0.407$ because $N$ is finer than $D$). **Exact.**

---

### 2. Independent Power Check at Primary Setting ($q=8, \kappa=12$: $m=4096, h=1/64, hm=64$)

With 4096 trials per law and $\alpha = 0.005$ (exact binomial CI half-width $\approx 0.02$), every one of the 10 registered decisions clears its bar comfortably:

- **Classifier $F$** (thresholds $J^2 \le 4 \Rightarrow S$, $A \le 16 \Rightarrow D$, $J^2 \le 512 \Rightarrow U$, else $B$):
  - $S$: $\mathbb{E}[J^2] \lesssim 0.38 \implies$ accuracy $\approx \mathbf{98.5\%} \gg 0.80$.
  - $U$: $J^2 \sim 192\chi_1^2$ ($\approx 11.5\%$ below $4$, $\approx 10.3\%$ above $512$), $A \sim 8064\chi_2^2 \implies$ accuracy $\approx \mathbf{78.2\%} \gg 0.60$.
  - $D$: $J^2 \sim 8256\chi_1^2$, $A \approx 0.06 \implies$ accuracy $\approx \mathbf{98.1\%} \gg 0.60$.
  - $B$: $J^2 \sim 4224\chi_1^2$ ($\approx 27.2\%$ below $512$) $\implies$ accuracy $\approx \mathbf{72.6\%} > 0.60$.
  - $H$: $\operatorname{Var}_H(J) = (1 + h/2)m \approx 4128 \implies \mathbb{P}_H(J^2 \le 4) \approx \mathbf{2.5\%} \ll 0.20$.

- **Classifier $G$** (merged $D \approx 24{,}363$, $t_J = .015 h^{1/4} D \approx 129.2$, $t_V = .8 h^{3/4} D \approx 861.4$; trimer stage $J_{\mathcal{T}}^2 \le \sqrt{8} \approx 2.83$, $A_{\mathcal{T}} \le 2\sqrt{8} \approx 5.66$):
  - Merged gate false-rejection on turns ($U,D,B$): $\operatorname{Var}(J) = 3(1-h)m = 12{,}096 \implies \mathbb{P}(J^2 \le 129.2) \approx 8.2\%$; inner swaps give 1D $V \approx 170.1\chi_1^2 \implies \mathbb{P}(V > 861.4) \approx 2.4\%$; combined gate loss $\approx 10.5\%$.
  - $S$: $\mathbb{E}[J^2] \lesssim 0.56 \implies$ accuracy $> \mathbf{99.9\%} \gg 0.80$.
  - $H$: confirmed $\operatorname{Var}_H(J) = \frac{3}{2}(1-h)m \approx 6048$ (so $11.6\%$ already caught by $J^2 \le 129.2$) and $V \approx 6048\chi_2^2 = \mathrm{Exp}(12{,}096)$ ($\mathbb{P}(V \le 861.4) \approx 6.9\%$), giving overall $G$ accuracy on $H$ $\approx 1 - 0.884 \times 0.069 \approx \mathbf{93.9\%} \gg 0.80$.
  - Turn classes after trimer stage ($hm = 64$): $U \approx \mathbf{86\%}$, $D \approx \mathbf{78\%}$, $B \approx 0.895 \times 0.798 \approx \mathbf{71.4\%}$ — all clearing $0.60$ with $>4.5\sigma$ margin, matching your `.65–.75` planning range.

---

### 3. On the Theoretical Status of the Display Powers `.015 h^(1/4)` and `.8 h^(3/4)`

At $h = m^{-1/2}$, these correspond to $a_n \propto m^{-1/8}$ and $b_n \propto m^{-3/8}$, well below the $b_n \gg m^{-1/12}$ threshold of our proved $\mathbb{E}D$-scaled Fourier smoothing bound. Assessing the two suggested proof routes candidly:
1. **BBL real stability on binary images does *not* immediately close this:** BBL makes each individual diagonal count $K_{aa}$ Poisson-binomial (giving $O(\sigma^{-1/2})$ Berry–Esseen on $K_{aa}$ alone), but $R_a = K_{aa} - \frac{1}{3}\sum_c K_{cc}$ is a *difference* of correlated diagonal counts (not Poisson-binomial), and $K_{aa} = \frac{1}{3}(N-D) + R_a$ is masked by $\sqrt{\mathbb{E}D}$-scale fluctuations in $D$.
2. **Small-ball inversion at scale $\sqrt{\tau}$ via martingale bracket:** This *would* work in principle ($\tau \ge \sqrt{a_n b_n}\mathbb{E}D \gtrsim m^{3/4} \to \infty$), but it requires proving $\operatorname{Var}(\langle M \rangle_T) = o(\tau^2)$ uniformly over all steady swap graphs when $\tau \ll \mathbb{E}D$—a genuinely separate theorem we have not yet proved.

**Recommendation:** Simply **distinguish the proved asymptotic theorem from the finite display rule** (which line 24 already signals cleanly!). Keep the uniform asymptotic guarantee attached strictly to the conservative proved schedule ($b \ge m^{-1/16}$ in [four.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/notes/four.md)), and present `.015 h^(1/4)` and `.8 h^(3/4)` transparently as pre-locked finite-size display settings chosen because $m^{-1/16} \approx 0.60$ has no room at $m=4096$. (Optionally tighten the sentence in line 24 to state this distinction directly—non-blocking.)

Everything checks out cleanly; **GO** to lock and run T43.

----Gemini Neon
